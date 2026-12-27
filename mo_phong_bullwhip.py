"""
Mô phỏng Monte Carlo kết hợp CRN cho chuỗi cung ứng 3 cấp (R -> D -> M)
Đề tài: Ảnh hưởng của độ trễ chia sẻ thông tin nhu cầu đến hiệu ứng Bullwhip
Cấu hình: rho in {0.3, 0.5, 0.8}, tau in {1, 2, 3, 4, 5}, 2 phương án (opt, sub)
Tự động xuất:
  1) File Excel gồm 5 bảng rút gọn (đã làm tròn) + Phụ lục đủ 30 tổ hợp
  2) File Word chứa sẵn 5 bảng rút gọn kẻ khung chuẩn (copy thẳng vào báo cáo)
  3) Bộ 13 biểu đồ cho 4 câu hỏi nghiên cứu
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# =============================================================================
# 1. THAM SỐ CỐ ĐỊNH VÀ THAM SỐ KHẢO SÁT
# =============================================================================
MU = 100.0                  # Nhu cầu trung bình dài hạn
SIGMA_EPS = 10.0            # Độ lệch chuẩn nhiễu trắng
T_R = T_D = T_M = 2         # Thời gian giao hàng/sản xuất (độ dịch thực tế T_i + 1 = 3 kỳ)
N = 1000                    # Số kỳ mô phỏng
N_BURN = 200                # Số kỳ loại bỏ ban đầu (burn-in) -> N_eff = 800
PAD = 10                    # Số kỳ đệm lịch sử tránh trượt chỉ số âm
TOTAL = PAD + N
START = PAD + N_BURN        # Vị trí bắt đầu tính thống kê

R_MC = 500                  # Số lần lặp Monte Carlo
RHOS = [0.3, 0.5, 0.8]
TAUS = [1, 2, 3, 4, 5]
MODES = ["opt", "sub"]

OUT_DIR = "ket_qua_mo_phong"
os.makedirs(OUT_DIR, exist_ok=True)


# =============================================================================
# 2. CÁC HÀM TOÁN HỌC VÀ MÔ PHỎNG 1 CHUỖI
# =============================================================================
def tinh_he_so_K(rho, tau, mode):
    """Tính bộ hệ số phản ứng dự báo (K_R, K_D, K_M)."""
    K_R = rho * (1 - rho ** (T_R + 1)) / (1 - rho)
    if mode == "opt":
        K_D = rho * (1 - rho ** (tau + T_D + 1)) / (1 - rho)
        K_M = rho * (1 - rho ** (tau + T_D + T_M + 1)) / (1 - rho)
    else:
        K_D = (rho ** (tau + 1)) * (1 - rho ** (T_D + 1)) / (1 - rho)
        K_M = (rho ** (tau + 1)) * (1 - rho ** (T_M + 1)) / (1 - rho)
    return K_R, K_D, K_M


def bwe_ly_thuyet(K, rho):
    """Công thức giải tích BWE(K) = 1 + 2K(1 - rho)(1 + K)."""
    return 1.0 + 2.0 * K * (1.0 - rho) * (1.0 + K)


def sinh_chuoi_nhu_cau(rho, rng):
    """Sinh R_MC chuỗi nhu cầu dừng AR(1) dùng chung (CRN) cho một mức rho."""
    sigma_D = SIGMA_EPS / np.sqrt(1.0 - rho ** 2)
    D_all = np.zeros((R_MC, TOTAL))
    D_all[:, 0] = rng.normal(MU, sigma_D, size=R_MC)
    eps = rng.normal(0.0, SIGMA_EPS, size=(R_MC, TOTAL))
    for t in range(1, TOTAL):
        D_all[:, t] = MU + rho * (D_all[:, t - 1] - MU) + eps[:, t]
    return D_all


def mo_phong_mot_chuoi(D, K_R, K_D, K_M, tau):
    """Chạy 1 lần mô phỏng từ chuỗi nhu cầu D (độ dài PAD + N)."""
    O_R = np.full(TOTAL, MU)
    O_D = np.full(TOTAL, MU)
    O_M = np.full(TOTAL, MU)

    O_R[PAD:] = D[PAD:] + K_R * (D[PAD:] - D[PAD - 1 : TOTAL - 1])
    O_D[PAD:] = D[PAD - tau : TOTAL - tau] + K_D * (
        D[PAD - tau : TOTAL - tau] - D[PAD - tau - 1 : TOTAL - tau - 1]
    )
    O_M[PAD:] = D[PAD - tau : TOTAL - tau] + K_M * (
        D[PAD - tau : TOTAL - tau] - D[PAD - tau - 1 : TOTAL - tau - 1]
    )

    dNS_R = np.zeros(TOTAL)
    dNS_D = np.zeros(TOTAL)
    dNS_M = np.zeros(TOTAL)

    dNS_R[PAD:] = O_R[PAD - T_R - 1 : TOTAL - T_R - 1] - D[PAD:]
    dNS_D[PAD:] = O_D[PAD - T_D - 1 : TOTAL - T_D - 1] - O_R[PAD:]
    dNS_M[PAD:] = O_M[PAD - T_M - 1 : TOTAL - T_M - 1] - O_D[PAD:]

    return O_R, O_D, O_M, np.cumsum(dNS_R), np.cumsum(dNS_D), np.cumsum(dNS_M)


# =============================================================================
# 3. CHẠY THỰC NGHIỆM 30 TỔ HỢP (MONTE CARLO + CRN)
# =============================================================================
rows = []
sample_series = {}

for idx_rho, rho in enumerate(RHOS):
    rng = np.random.default_rng(2026 + idx_rho)
    D_all = sinh_chuoi_nhu_cau(rho, rng)
    var_D_th = (SIGMA_EPS ** 2) / (1.0 - rho ** 2)
    bwe_ceil = (1.0 + rho) / (1.0 - rho)

    for mode in MODES:
        for tau in TAUS:
            K_R, K_D, K_M = tinh_he_so_K(rho, tau, mode)
            bwe_R_l, bwe_D_l, bwe_M_l = [], [], []
            std_R_l, std_D_l, std_M_l = [], [], []
            varNS_R_l, varNS_D_l, varNS_M_l = [], [], []
            neg_M_l = []

            for r in range(R_MC):
                D = D_all[r]
                O_R, O_D, O_M, NS_R, NS_D, NS_M = mo_phong_mot_chuoi(D, K_R, K_D, K_M, tau)

                D_s = D[START:]
                OR_s, OD_s, OM_s = O_R[START:], O_D[START:], O_M[START:]
                NSR_s, NSD_s, NSM_s = NS_R[START:], NS_D[START:], NS_M[START:]

                var_D = np.var(D_s, ddof=1)
                bwe_R_l.append(np.var(OR_s, ddof=1) / var_D)
                bwe_D_l.append(np.var(OD_s, ddof=1) / var_D)
                bwe_M_l.append(np.var(OM_s, ddof=1) / var_D)

                std_R_l.append(np.std(OR_s, ddof=1))
                std_D_l.append(np.std(OD_s, ddof=1))
                std_M_l.append(np.std(OM_s, ddof=1))

                varNS_R_l.append(np.var(NSR_s, ddof=1))
                varNS_D_l.append(np.var(NSD_s, ddof=1))
                varNS_M_l.append(np.var(NSM_s, ddof=1))
                neg_M_l.append(np.mean(OM_s < 0) * 100.0)

                if r == 0 and tau in (1, 5):
                    sample_series[(rho, mode, tau)] = (D_s[:80], OR_s[:80], OD_s[:80], OM_s[:80])

            bwe_R_mp, bwe_D_mp, bwe_M_mp = np.mean(bwe_R_l), np.mean(bwe_D_l), np.mean(bwe_M_l)
            bwe_R_lt = bwe_ly_thuyet(K_R, rho)
            bwe_D_lt = bwe_ly_thuyet(K_D, rho)
            bwe_M_lt = bwe_ly_thuyet(K_M, rho)

            rows.append({
                "rho": rho, "mode": mode, "tau": tau,
                "VarD_LT": var_D_th, "BWE_Ceil": bwe_ceil,
                "K_R": K_R, "K_D": K_D, "K_M": K_M,
                "BWE_R_MP": bwe_R_mp, "BWE_R_LT": bwe_R_lt,
                "BWE_D_MP": bwe_D_mp, "BWE_D_LT": bwe_D_lt,
                "Err_D_pct": abs(bwe_D_mp - bwe_D_lt) / bwe_D_lt * 100.0,
                "BWE_M_MP": bwe_M_mp, "BWE_M_LT": bwe_M_lt,
                "Err_M_pct": abs(bwe_M_mp - bwe_M_lt) / bwe_M_lt * 100.0,
                "Std_OR": np.mean(std_R_l),
                "Std_OD": np.mean(std_D_l),
                "Std_OM": np.mean(std_M_l),
                "Neg_OM_pct": np.mean(neg_M_l),
                "VarNS_R": np.mean(varNS_R_l),
                "VarNS_D": np.mean(varNS_D_l),
                "VarNS_M": np.mean(varNS_M_l),
            })

df = pd.DataFrame(rows)


# =============================================================================
# 4. TẠO 5 BẢNG RÚT GỌN SẴN SÀNG COPY VÀO BÁO CÁO (6-8 DÒNG/BẢNG)
# =============================================================================
MODE_VN = {"opt": "Tối ưu", "sub": "Không tối ưu"}

# Bảng 3.1: Tham số và cấu hình mô phỏng
df_b31 = pd.DataFrame([
    ["Nhu cầu trung bình (μ)", "100", "Đơn vị/kỳ; mức nền dài hạn của chuỗi nhu cầu AR(1)"],
    ["Độ lệch chuẩn nhiễu (σ_ε)", "10", "Đơn vị/kỳ (= 10% μ); đủ biến động nhưng ít đơn âm"],
    ["Thời gian giao hàng (T_R, T_D, T_M)", "2, 2, 2", "Kỳ (độ dịch nhận hàng thực tế T_i + 1 = 3 kỳ)"],
    ["Độ dài mô phỏng & burn-in", "N = 1000; burn-in = 200", "Giữ N_eff = 800 kỳ ổn định cuối để tính thống kê"],
    ["Kỳ đệm lịch sử (pad)", "10", "Kỳ (pad ≥ max(τ) + max(T_i) + 2 = 9, tránh trượt chỉ số)"],
    ["Lặp Monte Carlo & CRN", f"R_MC = {R_MC}; seed = 2026 + idx_ρ", "Dùng chung chuỗi D_t theo từng mức ρ để khử nhiễu mẫu"],
    ["Hệ số tự hồi quy (ρ)", "{0.3, 0.5, 0.8}", "Đại diện tự tương quan thấp, trung bình và cao"],
    ["Độ trễ (τ) & Phương án dự báo", "τ ∈ {1..5}; opt & sub", "Tổng 3 × 5 × 2 = 30 tổ hợp khảo sát (τ_R = 0 cố định)"],
], columns=["Tham số / Cấu hình", "Giá trị", "Ý nghĩa và cơ sở lựa chọn"])

b32_rows, b33_rows, b34_rows, b35_rows, q4_num_rows = [], [], [], [], []
for rho in RHOS:
    for mode in MODES:
        sub = df[(df["rho"] == rho) & (df["mode"] == mode)]
        r1 = sub[sub["tau"] == 1].iloc[0]
        r5 = sub[sub["tau"] == 5].iloc[0]
        err_max = max(sub["Err_D_pct"].max(), sub["Err_M_pct"].max())
        m_lbl = MODE_VN[mode]

        # Bảng 3.2: BWE mô phỏng / lý thuyết tại τ = 1, 5 (Câu hỏi 1)
        b32_rows.append({
            "ρ": f"{rho:.1f}",
            "Phương án": m_lbl,
            "BWE_R (MP / LT)": f"{r1['BWE_R_MP']:.3f} / {r1['BWE_R_LT']:.3f}",
            "BWE_D τ=1 (MP / LT)": f"{r1['BWE_D_MP']:.3f} / {r1['BWE_D_LT']:.3f}",
            "BWE_D τ=5 (MP / LT)": f"{r5['BWE_D_MP']:.3f} / {r5['BWE_D_LT']:.3f}",
            "BWE_M τ=1 (MP / LT)": f"{r1['BWE_M_MP']:.3f} / {r1['BWE_M_LT']:.3f}",
            "BWE_M τ=5 (MP / LT)": f"{r5['BWE_M_MP']:.3f} / {r5['BWE_M_LT']:.3f}",
            "Err_max (%)": f"{err_max:.2f}%",
        })

        # Bảng 3.3: Độ lệch chuẩn đơn hàng Std(O) và tỷ lệ đơn âm (Câu hỏi 2)
        b33_rows.append({
            "ρ": f"{rho:.1f}",
            "Phương án": m_lbl,
            "Std(O_R)": f"{r1['Std_OR']:.2f}",
            "Std(O_D) (τ=1)": f"{r1['Std_OD']:.2f}",
            "Std(O_D) (τ=5)": f"{r5['Std_OD']:.2f}",
            "Std(O_M) (τ=1)": f"{r1['Std_OM']:.2f}",
            "Std(O_M) (τ=5)": f"{r5['Std_OM']:.2f}",
            "O_M < 0 (τ=5)": f"{r5['Neg_OM_pct']:.2f}%",
        })

        # Bảng 3.4: Phương sai tồn kho ròng Var(NS) tại τ = 1, 5 (Câu hỏi 3)
        b34_rows.append({
            "ρ": f"{rho:.1f}",
            "Phương án": m_lbl,
            "Var(NS_R)": f"{r1['VarNS_R']:,.1f}",
            "Var(NS_D) (τ=1)": f"{r1['VarNS_D']:,.1f}",
            "Var(NS_D) (τ=5)": f"{r5['VarNS_D']:,.1f}",
            "Var(NS_M) (τ=1)": f"{r1['VarNS_M']:,.1f}",
            "Var(NS_M) (τ=5)": f"{r5['VarNS_M']:,.1f}",
        })

        # Bảng 3.5: Mức thay đổi khi giảm τ từ 5 về 1 (Câu hỏi 4)
        d_bwe_d = r1["BWE_D_MP"] - r5["BWE_D_MP"]
        d_bwe_d_pct = d_bwe_d / r5["BWE_D_MP"] * 100.0
        d_bwe_m = r1["BWE_M_MP"] - r5["BWE_M_MP"]
        d_bwe_m_pct = d_bwe_m / r5["BWE_M_MP"] * 100.0
        d_ns_d_pct = (r1["VarNS_D"] - r5["VarNS_D"]) / r5["VarNS_D"] * 100.0
        d_ns_m_pct = (r1["VarNS_M"] - r5["VarNS_M"]) / r5["VarNS_M"] * 100.0

        b35_rows.append({
            "ρ": f"{rho:.1f}",
            "Phương án": m_lbl,
            "ΔBWE_D": f"{d_bwe_d:+.3f}",
            "ΔBWE_D (%)": f"{d_bwe_d_pct:+.2f}%",
            "ΔBWE_M": f"{d_bwe_m:+.3f}",
            "ΔBWE_M (%)": f"{d_bwe_m_pct:+.2f}%",
            "ΔVar(NS_D) (%)": f"{d_ns_d_pct:+.2f}%",
            "ΔVar(NS_M) (%)": f"{d_ns_m_pct:+.2f}%",
        })
        q4_num_rows.append({
            "rho": rho, "mode": mode,
            "dBWE_D_pct": d_bwe_d_pct, "dBWE_M_pct": d_bwe_m_pct,
            "dVarNS_D_pct": d_ns_d_pct, "dVarNS_M_pct": d_ns_m_pct,
        })

df_b32 = pd.DataFrame(b32_rows)
df_b33 = pd.DataFrame(b33_rows)
df_b34 = pd.DataFrame(b34_rows)
df_b35 = pd.DataFrame(b35_rows)
df_q4 = pd.DataFrame(q4_num_rows)


# =============================================================================
# 5. XUẤT EXCEL (5 SHEET RÚT GỌN + PHỤ LỤC 30 TỔ HỢP)
# =============================================================================
excel_path = os.path.join(OUT_DIR, "ket_qua_mo_phong_tau_1_5.xlsx")
with pd.ExcelWriter(excel_path) as writer:
    df_b31.to_excel(writer, sheet_name="Bang_3.1_Tham_so", index=False)
    df_b32.to_excel(writer, sheet_name="Bang_3.2_BWE", index=False)
    df_b33.to_excel(writer, sheet_name="Bang_3.3_Std_va_Am", index=False)
    df_b34.to_excel(writer, sheet_name="Bang_3.4_VarNS", index=False)
    df_b35.to_excel(writer, sheet_name="Bang_3.5_Cau_hoi_4", index=False)
    df.round(4).to_excel(writer, sheet_name="Phu_luc_30_to_hop", index=False)


# =============================================================================
# 6. XUẤT FILE WORD CHỨA SẴN 5 BẢNG KẺ KHUNG CHUẨN (COPY THẲNG VÀO BÁO CÁO)
# =============================================================================
def xuat_file_word_bang(docx_path):
    try:
        from docx import Document
        from docx.shared import Pt, Cm, RGBColor
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
        from docx.oxml import OxmlElement, parse_xml
        from docx.oxml.ns import qn, nsdecls
    except ImportError:
        print("Lưu ý: Chưa cài python-docx nên bỏ qua xuất Word (chạy: pip install python-docx).")
        return

    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.top_margin, sec.bottom_margin = Cm(2.0), Cm(2.0)
    sec.left_margin, sec.right_margin = Cm(2.8), Cm(2.0)

    NAVY = "1B365D"
    ZEBRA = "F4F7FA"
    BORDER = "B8C4D0"
    C_NAVY = RGBColor(0x1B, 0x36, 0x5D)
    C_TEXT = RGBColor(0x1F, 0x29, 0x33)
    C_MUTED = RGBColor(0x52, 0x60, 0x6D)
    C_WHITE = RGBColor(0xFF, 0xFF, 0xFF)

    def fmt_run(r, size=10.0, bold=False, italic=False, color=C_TEXT):
        r.font.name = "Times New Roman"
        r.font.size = Pt(size)
        r.bold = bold
        r.italic = italic
        r.font.color.rgb = color
        rPr = r._r.get_or_add_rPr()
        rFonts = rPr.find(qn("w:rFonts"))
        if rFonts is None:
            rFonts = OxmlElement("w:rFonts")
            rPr.insert(0, rFonts)
        for k in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
            rFonts.set(qn(k), "Times New Roman")

    def style_cell(cell, width_cm, fill=None, top=("single", 4, BORDER),
                   bottom=("single", 4, BORDER), left=("single", 4, BORDER), right=("single", 4, BORDER)):
        tcPr = cell._tc.get_or_add_tcPr()
        tw = int(round(width_cm * 566.929))
        tcPr.append(parse_xml(f'<w:tcW {nsdecls("w")} w:w="{tw}" w:type="dxa"/>'))
        if fill:
            tcPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill}"/>'))
        bdr = "".join(
            f'<w:{s} w:val="{sp[0]}" w:sz="{sp[1]}" w:space="0" w:color="{sp[2]}"/>'
            for s, sp in [("top", top), ("bottom", bottom), ("left", left), ("right", right)]
        )
        tcPr.append(parse_xml(f'<w:tcBorders {nsdecls("w")}>{bdr}</w:tcBorders>'))
        tcPr.append(parse_xml(
            f'<w:tcMar {nsdecls("w")}>'
            f'<w:top w:w="70" w:type="dxa"/><w:bottom w:w="70" w:type="dxa"/>'
            f'<w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/></w:tcMar>'
        ))
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    # Tiêu đề hướng dẫn ngắn đầu file
    p_top = doc.add_paragraph()
    p_top.paragraph_format.space_after = Pt(3)
    fmt_run(p_top.add_run("BỘ BẢNG SỐ LIỆU RÚT GỌN — SẴN SÀNG COPY VÀO BÁO CÁO (MỤC III)"),
            size=12.5, bold=True, color=C_NAVY)
    p_sub = doc.add_paragraph()
    p_sub.paragraph_format.space_after = Pt(10)
    fmt_run(p_sub.add_run(
        f"Xuất tự động từ mo_phong_bullwhip.py (R_MC = {R_MC}, N_eff = {N - N_BURN}, CRN). "
        "Click biểu tượng dấu cộng góc trên trái từng bảng để Ctrl+C / Ctrl+V trực tiếp vào bài báo cáo."
    ), size=9.8, italic=True, color=C_MUTED)

    def add_academic_table(caption, df_tbl, col_widths, alignments, note, font_size=9.5):
        p_cap = doc.add_paragraph()
        p_cap.paragraph_format.space_before = Pt(8)
        p_cap.paragraph_format.space_after = Pt(4)
        p_cap.paragraph_format.keep_with_next = True
        fmt_run(p_cap.add_run(caption), size=11.0, bold=True, color=C_NAVY)

        nrows, ncols = len(df_tbl) + 1, len(df_tbl.columns)
        tbl = doc.add_table(rows=nrows, cols=ncols)
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tbl.autofit = False
        total_tw = int(round(sum(col_widths) * 566.929))
        tbl._tbl.tblPr.append(parse_xml(f'<w:tblLayout {nsdecls("w")} w:type="fixed"/>'))
        tbl._tbl.tblPr.append(parse_xml(f'<w:tblW {nsdecls("w")} w:w="{total_tw}" w:type="dxa"/>'))
        grid = tbl._tbl.tblGrid
        for c in list(grid):
            grid.remove(c)
        for w_cm in col_widths:
            grid.append(parse_xml(f'<w:gridCol {nsdecls("w")} w:w="{int(round(w_cm * 566.929))}"/>'))

        # Header row
        hdr_row = tbl.rows[0]
        trPr = hdr_row._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:tblHeader"))
        trPr.append(OxmlElement("w:cantSplit"))
        for j, col_name in enumerate(df_tbl.columns):
            cell = hdr_row.cells[j]
            style_cell(cell, col_widths[j], fill=NAVY,
                       top=("single", 8, NAVY), bottom=("single", 8, NAVY),
                       left=("single", 4, "3A5A80"), right=("single", 4, "3A5A80"))
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            fmt_run(p.add_run(str(col_name)), size=font_size, bold=True, color=C_WHITE)

        # Data rows
        for i in range(len(df_tbl)):
            row = tbl.rows[i + 1]
            row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            fill = ZEBRA if (i % 2 == 1) else None
            is_last = (i == len(df_tbl) - 1)
            for j, val in enumerate(df_tbl.iloc[i]):
                cell = row.cells[j]
                style_cell(cell, col_widths[j], fill=fill,
                           bottom=("single", 8, NAVY) if is_last else ("single", 4, BORDER))
                p = cell.paragraphs[0]
                p.alignment = alignments[j]
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1.15
                is_bold = (j == 0 and ncols >= 7)
                fmt_run(p.add_run(str(val)), size=font_size, bold=is_bold, color=C_TEXT)

        p_note = doc.add_paragraph()
        p_note.paragraph_format.space_before = Pt(3)
        p_note.paragraph_format.space_after = Pt(8)
        p_note.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        fmt_run(p_note.add_run(note), size=9.2, italic=True, color=C_MUTED)

    L, C, R = WD_ALIGN_PARAGRAPH.LEFT, WD_ALIGN_PARAGRAPH.CENTER, WD_ALIGN_PARAGRAPH.RIGHT

    add_academic_table(
        "Bảng 3.1. Các tham số đầu vào và cấu hình thực nghiệm mô phỏng",
        df_b31, [4.6, 4.4, 7.2], [L, C, L],
        "Ghi chú: Giá trị trung bình được tính qua 500 lần lặp độc lập; mỗi mức ρ dùng chung ma trận nhu cầu dừng (CRN).",
        font_size=9.8,
    )
    add_academic_table(
        "Bảng 3.2. Chỉ số BWE mô phỏng (MP) và lý thuyết (LT) tại các mốc biên τ = 1 và τ = 5",
        df_b32, [0.9, 2.0, 2.25, 2.35, 2.35, 2.35, 2.35, 1.65], [C, L, C, C, C, C, C, R],
        "Ghi chú: BWE_R không đổi theo τ (τ_R = 0). Trần lý thuyết (1+ρ)/(1−ρ) lần lượt là 1.857 (ρ=0.3), 3.000 (ρ=0.5) và 9.000 (ρ=0.8). "
        "Err_max là sai số tương đối lớn nhất giữa MP và LT trên toàn bộ τ ∈ {1..5}. Bảng đủ 30 tổ hợp lưu tại tệp Excel đính kèm QR.",
        font_size=9.2,
    )
    add_academic_table(
        "Bảng 3.3. Độ lệch chuẩn đơn hàng/sản lượng Std(O) tại τ = 1, 5 và tỷ lệ đơn hàng âm",
        df_b33, [1.0, 2.2, 2.1, 2.2, 2.2, 2.2, 2.2, 2.1], [C, L, R, R, R, R, R, R],
        "Ghi chú: Đơn vị của Std(O) là đơn vị/kỳ. Tỷ lệ đơn hàng âm O_M < 0 (%) chỉ xuất hiện đáng kể tại kịch bản biên ρ = 0.8, τ = 5 (tối ưu), sát với mức lý thuyết 1.44%.",
        font_size=9.5,
    )
    add_academic_table(
        "Bảng 3.4. Phương sai tồn kho ròng Var(NS) của ba cấp tại các mốc biên τ = 1 và τ = 5",
        df_b34, [1.0, 2.3, 2.3, 2.65, 2.65, 2.65, 2.65], [C, L, R, R, R, R, R],
        "Ghi chú: Đơn vị đo là (đơn vị)². Var(NS_R) không đổi theo τ nhờ áp dụng CRN; cấp phân phối (D) luôn có phương sai tồn kho ròng lớn nhất ở mọi kịch bản.",
        font_size=9.5,
    )
    add_academic_table(
        "Bảng 3.5. Mức thay đổi tuyệt đối và phần trăm (%) của BWE và Var(NS) khi giảm τ từ 5 về 1",
        df_b35, [0.9, 2.1, 1.9, 2.2, 1.9, 2.2, 2.5, 2.5], [C, L, R, R, R, R, R, R],
        "Ghi chú: Quy ước dấu âm (−) là biến động giảm (cải thiện), dấu dương (+) là biến động tăng; tính theo công thức (Giá_trị(τ=1) − Giá_trị(τ=5)) / Giá_trị(τ=5) × 100%.",
        font_size=9.4,
    )

    doc.save(docx_path)
    print(f"Đã xuất file Word bảng số liệu tại: {docx_path}")


word_tables_path = os.path.join(OUT_DIR, "Bang_so_lieu_copy_vao_bao_cao.docx")
xuat_file_word_bang(word_tables_path)

max_err = max(df["Err_D_pct"].max(), df["Err_M_pct"].max())
neg_border = df[(df["rho"] == 0.8) & (df["mode"] == "opt") & (df["tau"] == 5)]["Neg_OM_pct"].iloc[0]
print(f"Hoàn tất! Sai số BWE lớn nhất so với lý thuyết: {max_err:.2f}%")
print(f"Tỷ lệ đơn hàng âm O_M < 0 tại kịch bản biên (rho=0.8, tau=5, opt): {neg_border:.2f}%")
print(f"Đã lưu kết quả Excel tại: {excel_path}")


# =============================================================================
# 7. VẼ BỘ BIỂU ĐỒ CHO 4 CÂU HỎI NGHIÊN CỨU
# =============================================================================
plt.rcParams["font.size"] = 10

# --- Câu hỏi 1: BWE theo tau (Hình 3.1 - 3.3) ---
for rho in RHOS:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    ceil_val = (1.0 + rho) / (1.0 - rho)
    for ax, mode, title in zip(axes, MODES, ["Tối ưu (MMSE)", "Không tối ưu (Sub-optimal)"]):
        sub = df[(df["rho"] == rho) & (df["mode"] == mode)]
        ax.plot(sub["tau"], sub["BWE_R_MP"], "o-", label="Bán lẻ (R)")
        ax.plot(sub["tau"], sub["BWE_D_MP"], "s-", label="Phân phối (D)")
        ax.plot(sub["tau"], sub["BWE_M_MP"], "^--", label="Sản xuất (M)")
        ax.axhline(1.0, color="gray", linestyle=":", linewidth=1, label="BWE = 1")
        if mode == "opt":
            ax.axhline(ceil_val, color="crimson", linestyle="-.", linewidth=1,
                       label=f"Trần LT ({ceil_val:.3f})")
        ax.set_title(f"{title} (ρ = {rho})")
        ax.set_xlabel("Độ trễ thông tin τ (kỳ)")
        ax.set_xticks(TAUS)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8.5)
    axes[0].set_ylabel("Chỉ số BWE")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, f"Q1_BWE_rho_{rho}.png"), dpi=200)
    plt.close(fig)

# --- Câu hỏi 2: Chuỗi đơn hàng sau burn-in, kỳ 200-279 (Hình 3.4 - 3.9) ---
t_axis = np.arange(N_BURN, N_BURN + 80)
for rho in RHOS:
    for mode in MODES:
        D1, OR1, OD1, OM1 = sample_series[(rho, mode, 1)]
        _, OR5, OD5, OM5 = sample_series[(rho, mode, 5)]
        fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8), sharey=True)
        for ax, s1, s5, name in zip(axes, [OR1, OD1, OM1], [OR5, OD5, OM5],
                                    ["Bán lẻ (O_R)", "Phân phối (O_D)", "Sản xuất (O_M)"]):
            ax.plot(t_axis, D1, color="silver", linewidth=1.2, label="Nhu cầu D")
            ax.plot(t_axis, s1, linewidth=1.3, label="τ = 1")
            ax.plot(t_axis, s5, "--", linewidth=1.3, label="τ = 5")
            ax.set_title(name)
            ax.set_xlabel("Kỳ t (sau burn-in)")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8)
        axes[0].set_ylabel("Số lượng (đơn vị/kỳ)")
        label_mode = "Tối ưu" if mode == "opt" else "Không tối ưu"
        fig.suptitle(f"Biến động đơn hàng: ρ = {rho} — {label_mode}", y=1.02)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT_DIR, f"Q2_Orders_rho_{rho}_{mode}.png"), dpi=200, bbox_inches="tight")
        plt.close(fig)

# --- Câu hỏi 3: Phương sai tồn kho ròng Var(NS) (Hình 3.10 - 3.12) ---
for rho in RHOS:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    for ax, mode, title in zip(axes, MODES, ["Tối ưu (MMSE)", "Không tối ưu (Sub-optimal)"]):
        sub = df[(df["rho"] == rho) & (df["mode"] == mode)]
        ax.plot(sub["tau"], sub["VarNS_R"], "o-", label="Bán lẻ (R)")
        ax.plot(sub["tau"], sub["VarNS_D"], "s-", label="Phân phối (D)")
        ax.plot(sub["tau"], sub["VarNS_M"], "^--", label="Sản xuất (M)")
        ax.set_title(f"{title} (ρ = {rho})")
        ax.set_xlabel("Độ trễ thông tin τ (kỳ)")
        ax.set_xticks(TAUS)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8.5)
    axes[0].set_ylabel("Phương sai tồn kho ròng Var(NS)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, f"Q3_VarNS_rho_{rho}.png"), dpi=200)
    plt.close(fig)

# --- Câu hỏi 4: Biểu đồ cột % thay đổi khi giảm tau từ 5 về 1 (Hình 3.13) ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
x = np.arange(len(RHOS))
w = 0.19
cols = [("dBWE_D_pct", "BWE_D"), ("dBWE_M_pct", "BWE_M"),
        ("dVarNS_D_pct", "Var(NS_D)"), ("dVarNS_M_pct", "Var(NS_M)")]
for ax, mode, title in zip(axes, MODES, ["Tối ưu (MMSE)", "Không tối ưu (Sub-optimal)"]):
    sub = df_q4[df_q4["mode"] == mode].reset_index(drop=True)
    for k, (col, lbl) in enumerate(cols):
        bars = ax.bar(x + (k - 1.5) * w, sub[col], width=w, label=lbl)
        for b in bars:
            h = b.get_height()
            va = "bottom" if h >= 0 else "top"
            ax.text(b.get_x() + b.get_width() / 2, h, f"{h:+.1f}%",
                    ha="center", va=va, fontsize=7.5)
    ax.axhline(0, color="black", linewidth=1.0)
    ax.margins(y=0.16)
    ax.set_title(title)
    ax.set_xticks(x)
    ax.set_xticklabels([f"ρ = {r}" for r in RHOS])
    ax.set_ylabel("Thay đổi từ τ = 5 về τ = 1 (%)")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=8.5)
fig.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "Q4_Change_5to1.png"), dpi=200)
plt.close(fig)

print(f"Đã xuất toàn bộ 13 biểu đồ vào thư mục: {OUT_DIR}/")