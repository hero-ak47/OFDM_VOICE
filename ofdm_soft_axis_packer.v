`timescale 1ns / 1ps
// =============================================================================
// Dong goi soft bit + do timing thanh AXI-Stream, MOI SYMBOL = 1 GOI (TLAST o cuoi goi)
// De noi vao AXI DMA (S2MM), stream 32 bit.
//
// Goi (27 beat x 32 bit = 108 byte):
//   beat 0  : tim_re                                  (signed 32)
//   beat 1  : tim_im                                  (signed 32)
//   beat 2  : {sym_no[15:0], 10'd0, scale_shift[5:0]}
//   beat 3..26 (24 beat data, TLAST o beat 26):
//             {2'b00, w4, w3, w2, w1, w0},  moi w = {soft_i[2:0], soft_q[2:0]}
//             w0 la SC data den truoc.  120 SC / 5 = 24 beat vua du.
//
// Thu tu bit trong txStream: voi SC data thu n cua symbol: [2n] = soft_i, [2n+1] = soft_q.
//
// Equalizer khong co backpressure -> co FIFO dem noi bo (FIFO_AW bit dia chi).
// Mac dinh 256 beat = ~9 goi; tang neu DMA co the bi tre lau.
// overflow = 1 (sticky) neu FIFO day -> mat du lieu.
//
// Yeu cau: tim_valid den TRUOC soft_valid dau tien cua symbol do (dung voi equalizer),
//          va cach nhau it nhat 3 clock (thuc te ~9 clock).
// =============================================================================
module ofdm_soft_axis_packer #(
    parameter FIFO_AW = 8
)(
    input  wire        clk,
    input  wire        rst_n,

    input  wire        frame_start,      // reset bo dem symbol / dong goi

    input  wire        tim_valid,
    input  wire signed [31:0] tim_re,
    input  wire signed [31:0] tim_im,
    input  wire [5:0]  scale_shift,

    input  wire        soft_valid,
    input  wire [2:0]  soft_i,
    input  wire [2:0]  soft_q,

    output wire [31:0] m_axis_tdata,
    output wire        m_axis_tvalid,
    output wire        m_axis_tlast,
    input  wire        m_axis_tready,

    output reg         overflow,
    output reg  [15:0] pkt_cnt           // so goi da day vao FIFO (debug)
);
    // ------------------------------------------------------------ nhan vao
    reg [1:0]  hdr_cnt;
    reg [31:0] im_q;
    reg [31:0] h2_q;
    reg [15:0] sym_no;

    reg [2:0]  wcnt;                     // 0..4 : so word da gom trong beat dang lap
    reg [23:0] acc;                      // w0..w3
    reg [4:0]  bcnt;                     // 0..23 : beat data trong goi

    reg        push;
    reg [32:0] push_d;                   // {last, data}

    wire [5:0] w_new = {soft_i, soft_q};

    always @(posedge clk) begin
        if (!rst_n) begin
            hdr_cnt <= 0; im_q <= 0; h2_q <= 0; sym_no <= 0;
            wcnt <= 0; acc <= 0; bcnt <= 0;
            push <= 1'b0; push_d <= 0; pkt_cnt <= 0;
        end else begin
            push <= 1'b0;

            if (frame_start) begin
                sym_no  <= 0;
                wcnt    <= 0;
                bcnt    <= 0;
                hdr_cnt <= 0;
            end

            // ---- header: 3 beat lien tiep ----
            if (tim_valid) begin
                push   <= 1'b1;
                push_d <= {1'b0, tim_re};
                im_q   <= tim_im;
                h2_q   <= {sym_no, 10'd0, scale_shift};
                hdr_cnt <= 2'd1;
            end else if (hdr_cnt == 2'd1) begin
                push   <= 1'b1;
                push_d <= {1'b0, im_q};
                hdr_cnt <= 2'd2;
            end else if (hdr_cnt == 2'd2) begin
                push   <= 1'b1;
                push_d <= {1'b0, h2_q};
                hdr_cnt <= 2'd0;
            end

            // ---- data: 5 word / beat ----
            if (soft_valid) begin
                case (wcnt)
                    3'd0: begin acc[5:0]   <= w_new; wcnt <= 3'd1; end
                    3'd1: begin acc[11:6]  <= w_new; wcnt <= 3'd2; end
                    3'd2: begin acc[17:12] <= w_new; wcnt <= 3'd3; end
                    3'd3: begin acc[23:18] <= w_new; wcnt <= 3'd4; end
                    default: begin                               // word thu 5 -> day beat
                        push   <= 1'b1;
                        push_d <= {(bcnt == 5'd23), 2'b00, w_new, acc};
                        wcnt   <= 3'd0;
                        if (bcnt == 5'd23) begin
                            bcnt    <= 0;
                            sym_no  <= sym_no + 1'b1;
                            pkt_cnt <= pkt_cnt + 1'b1;
                        end else
                            bcnt <= bcnt + 1'b1;
                    end
                endcase
            end
        end
    end

    // ------------------------------------------------------------ FIFO (first-word-fall-through)
    reg [32:0]        mem [0:(1<<FIFO_AW)-1];
    reg [FIFO_AW:0]   wp, rp;

    wire empty = (wp == rp);
    wire full  = (wp[FIFO_AW] != rp[FIFO_AW]) && (wp[FIFO_AW-1:0] == rp[FIFO_AW-1:0]);

    wire [32:0] head = mem[rp[FIFO_AW-1:0]];

    assign m_axis_tdata  = head[31:0];
    assign m_axis_tlast  = head[32];
    assign m_axis_tvalid = !empty;

    always @(posedge clk) begin
        if (!rst_n) begin
            wp <= 0; rp <= 0; overflow <= 1'b0;
        end else begin
            if (push) begin
                if (full) overflow <= 1'b1;
                else begin
                    mem[wp[FIFO_AW-1:0]] <= push_d;
                    wp <= wp + 1'b1;
                end
            end
            if (m_axis_tvalid && m_axis_tready) rp <= rp + 1'b1;
        end
    end
endmodule
