`timescale 1ns / 1ps
// =============================================================================
// OFDM CP-strip + FFT feeder  (phien ban QPSK voice)
//
// So voi ban cu:
//   - CP_LEN mac dinh 64 (thay vi 96)
//   - So symbol la tin hieu chay (num_symbols) thay vi parameter, bo dem SYM_W bit
//   - Them 2 xung chinh timing tu ARM:
//        adj_late  : cua so FFT cua symbol KE TIEP lui ve SAU 1 mau  (keo dai 1 mau)
//        adj_early : cua so FFT cua symbol KE TIEP dich ve TRUOC 1 mau (rut ngan 1 mau)
//     Dung de bu troi clock giua 2 soundcard (xem muc "Theo doi timing" trong MD).
//
// Nguyen tac: chi ghi vao RAM cac mau pos = CP_LEN .. SYMLEN-1 (256 mau cua so FFT)
//   - adj_late : sau mau cuoi (pos = SYMLEN-1) chen 1 mau "dummy" (pos = SYMLEN, khong ghi)
//   - adj_early: mau cuoi cua symbol dong thoi la pos 0 cua symbol sau -> pos nhay thang ve 1
// =============================================================================
module ofdm_cp_fft_feeder #(
    parameter CP_LEN  = 64,
    parameter FFT_LEN = 256,
    parameter SYM_W   = 10,
    parameter IQ_W    = 32,
    parameter FFT_W   = 32,
    parameter DEPTH   = 512
)(
    input  wire                      clk,
    input  wire                      rst_n,

    input  wire                      frame_start,
    input  wire                      data_valid_in,
    input  wire signed [IQ_W-1:0]    data_i,
    input  wire signed [IQ_W-1:0]    data_q,

    input  wire [SYM_W-1:0]          num_symbols,   // nSym (ARM ghi truoc khi bat dau frame)
    input  wire                      adj_late,      // xung 1 clock
    input  wire                      adj_early,     // xung 1 clock

    output reg                       frame_done,
    output reg                       start_ignored,
    output reg                       overflow,

    output wire [2*FFT_W-1:0]        m_axis_tdata,
    output wire                      m_axis_tvalid,
    output wire                      m_axis_tlast,
    input  wire                      m_axis_tready,

    output reg  [SYM_W-1:0]          sym_idx,
    output wire                      sym_last
);
    localparam AW     = $clog2(DEPTH);
    localparam SYMLEN = CP_LEN + FFT_LEN;
    localparam PW     = $clog2(SYMLEN + 1);

    reg              run;
    reg [PW-1:0]     pos;
    reg [SYM_W-1:0]  sym;
    reg [AW-1:0]     wr_ptr, rd_ptr;
    reg [AW:0]       count;
    reg              pend_late, pend_early;
    reg [2*FFT_W-1:0] ram [0:DEPTH-1];
    reg [2*FFT_W-1:0] rd_q;

    wire in_win = (pos >= CP_LEN) && (pos < SYMLEN);   // 256 mau cua so FFT
    wire full   = (count == DEPTH);
    wire wr_en  = run && data_valid_in && in_win && !full;

    wire signed [FFT_W-1:0] i_ext = data_i;
    wire signed [FFT_W-1:0] q_ext = data_q;
    wire [2*FFT_W-1:0] wr_word = {q_ext, i_ext};
    initial if (IQ_W > FFT_W) $display("LOI: IQ_W (%0d) > FFT_W (%0d)", IQ_W, FFT_W);

    always @(posedge clk) if (wr_en) ram[wr_ptr] <= wr_word;

    // ------------------------------------------------------------ ghi
    always @(posedge clk) begin
        if (!rst_n) begin
            run <= 1'b0; pos <= 0; sym <= 0;
            pend_late <= 1'b0; pend_early <= 1'b0;
            frame_done <= 1'b0; start_ignored <= 1'b0; overflow <= 1'b0;
        end else begin
            frame_done <= 1'b0;

            if (adj_late)  pend_late  <= 1'b1;
            if (adj_early) pend_early <= 1'b1;

            if (run && data_valid_in && in_win && full) overflow <= 1'b1;

            if (frame_start) begin
                if (!run) begin
                    run <= 1'b1; pos <= 1; sym <= 0;
                    pend_late <= 1'b0; pend_early <= 1'b0;
                end else
                    start_ignored <= 1'b1;
            end else if (run && data_valid_in) begin
                if (pos == SYMLEN) begin
                    pos <= 0;                                   // mau dummy (adj_late)
                end else if (pos == SYMLEN-1) begin
                    if (sym == num_symbols - 1'b1) begin
                        run <= 1'b0; frame_done <= 1'b1; pos <= 0;
                    end else begin
                        sym <= sym + 1'b1;
                        if (pend_late && !pend_early)       pos <= SYMLEN;
                        else if (pend_early && !pend_late)  pos <= 1;
                        else                                pos <= 0;
                        pend_late <= 1'b0; pend_early <= 1'b0;
                    end
                end else
                    pos <= pos + 1'b1;
            end
        end
    end

    // ------------------------------------------------------------ doc (burst sang FFT IP)
    localparam R_IDLE = 1'b0, R_BURST = 1'b1;
    reg             rd_state;
    reg [PW-1:0]    rd_cnt;
    assign m_axis_tvalid = (rd_state == R_BURST);
    assign m_axis_tlast  = m_axis_tvalid && (rd_cnt == FFT_LEN-1);
    assign m_axis_tdata  = rd_q;
    assign sym_last      = (sym_idx == num_symbols - 1'b1);
    wire   rd_en         = m_axis_tvalid && m_axis_tready;

    wire [AW-1:0] rd_ptr_nxt = rd_en ? rd_ptr + 1'b1 : rd_ptr;
    always @(posedge clk) rd_q <= ram[rd_ptr_nxt];

    always @(posedge clk) begin
        if (!rst_n) begin
            wr_ptr <= 0; rd_ptr <= 0; count <= 0;
            rd_state <= R_IDLE; rd_cnt <= 0; sym_idx <= 0;
        end else begin
            rd_ptr <= rd_ptr_nxt;
            if (wr_en) wr_ptr <= wr_ptr + 1'b1;
            case ({wr_en, rd_en})
                2'b10: count <= count + 1'b1;
                2'b01: count <= count - 1'b1;
                default: ;
            endcase
            if (frame_start && !run) sym_idx <= 0;
            case (rd_state)
                R_IDLE:  if (count >= FFT_LEN) begin rd_state <= R_BURST; rd_cnt <= 0; end
                R_BURST: if (rd_en) begin
                            if (rd_cnt == FFT_LEN-1) begin
                                rd_state <= R_IDLE; rd_cnt <= 0;
                                if (sym_idx != num_symbols - 1'b1) sym_idx <= sym_idx + 1'b1;
                            end else rd_cnt <= rd_cnt + 1'b1;
                         end
            endcase
        end
    end
endmodule
