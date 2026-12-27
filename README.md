# Mô phỏng hiệu ứng Bullwhip trong chuỗi cung ứng 3 cấp ($R \rightarrow D \rightarrow M$)

Dự án cài đặt mô phỏng **Monte Carlo kết hợp Common Random Numbers (CRN)** bằng Python nhằm đánh giá ảnh hưởng của **độ trễ chia sẻ thông tin nhu cầu ($\tau$)** đến hiệu ứng Bullwhip ($BWE$), độ lệch chuẩn đơn hàng/sản lượng ($Std(O)$) và phương sai tồn kho ròng ($Var(NS)$) trong chuỗi cung ứng nối tiếp 3 cấp: **Bán lẻ ($R$) – Phân phối ($D$) – Sản xuất ($M$)**.

---

## 1. Tổng quan mô hình và tham số

- **Nhu cầu thị trường:** Quá trình tự hồi quy bậc nhất $\text{AR}(1)$ với trung bình dài hạn $\mu = 100$ và độ lệch chuẩn nhiễu trắng $\sigma_\varepsilon = 10$.
- **Chính sách đặt hàng:** Quy tắc *Order-up-to (OUT)* tuyến tính, thời gian giao hàng/sản xuất đồng nhất giữa ba cấp $T_R = T_D = T_M = 2$ (độ dịch nhận hàng thực tế $T_i + 1 = 3$ kỳ).
- **Khảo sát 30 tổ hợp thực nghiệm:**
  - Hệ số tự tương quan nhu cầu: $\rho \in \{0.3,\ 0.5,\ 0.8\}$
  - Độ trễ chia sẻ thông tin nhu cầu: $\tau \in \{1, 2, 3, 4, 5\}$ (cấp $R$ luôn giữ cố định $\tau_R = 0$)
  - Phương án dự báo: **Tối ưu (`opt` – MMSE)** và **Không tối ưu (`sub` – Sub-optimal)**
- **Cấu hình mô phỏng Monte Carlo:**
  - Số lần lặp: $R_{MC} = 500$ cho mỗi tổ hợp
  - Độ dài chuỗi: $N = 1000$ kỳ (loại bỏ $N_{\text{burn}} = 200$ kỳ quá độ ban đầu, giữ lại $N_{\text{eff}} = 800$ kỳ ổn định) + $10$ kỳ đệm lịch sử (`PAD = 10`)
  - Kỹ thuật CRN & tái lập kết quả: Dùng chung bộ chuỗi nhu cầu cho mọi mức $\tau$ và cả hai phương án dự báo trong cùng nhóm $\rho$, với `seed` cố định lần lượt là `2026`, `2027` và `2028`.

---

## 2. Cấu trúc thư mục

```text
.
├── mo_phong_bullwhip.py    # Mã nguồn chính chạy mô phỏng và xuất kết quả
└── README.md               # Tài liệu hướng dẫn
```

---

## 3. Yêu cầu hệ thống & Cài đặt

Dự án sử dụng **Python 3** cùng các thư viện:
- `numpy`
- `pandas`
- `matplotlib`
- `openpyxl` *(cần thiết nếu xuất file Excel `.xlsx`)*
- `python-docx` *(cần thiết nếu xuất file Word `.docx`)*

Cài đặt nhanh bằng `pip`:

```bash
pip install numpy pandas matplotlib openpyxl python-docx
```

---

## 4. Hướng dẫn chạy mô phỏng

Chạy trực tiếp file mã nguồn từ thư mục gốc của dự án:

```bash
python mo_phong_bullwhip.py
```

### Kết quả đầu ra tự động
Sau khi hoàn tất, script sẽ tự động xuất:
1. **File Excel (`.xlsx`):** Gồm các bảng số liệu rút gọn (đã làm tròn) và phụ lục đầy đủ 30 tổ hợp thực nghiệm.
2. **File Word (`.docx`):** Chứa sẵn các bảng kết quả kẻ khung chuẩn để đưa vào báo cáo.
3. **Bộ biểu đồ (`.png`):** Các đồ thị phục vụ phân tích 4 câu hỏi nghiên cứu ($BWE$, $Std(O)$, $Var(NS)$ và mức thay đổi $\Delta\%$ khi giảm $\tau$ từ 5 về 1 kỳ).

---

## 5. Các chỉ số đánh giá chính

| Chỉ số | Ý nghĩa |
| :--- | :--- |
| $BWE$ | Chỉ số hiệu ứng Bullwhip $\text{Var}(O) / \text{Var}(D)$, đối chiếu giữa mô phỏng (MP) và lý thuyết (LT) |
| $Std(O)$ | Độ lệch chuẩn đơn hàng/lệnh sản xuất (đơn vị/kỳ) và tỷ lệ đơn hàng âm ($O_M < 0$) |
| $Var(NS)$ | Phương sai tồn kho ròng của từng cấp $(\text{đơn vị})^2$ |
| $\text{Err}_\%$ | Sai số tương đối giữa giá trị mô phỏng và công thức giải tích: $\frac{\|BWE_{\text{MP}} - BWE_{\text{LT}}\|}{BWE_{\text{LT}}} \times 100\%$ |
| $\Delta\%$ | Phần trăm thay đổi khi rút ngắn độ trễ $\tau$ từ 5 về 1 kỳ: $\frac{X(\tau=1) - X(\tau=5)}{X(\tau=5)} \times 100\%$ |

---

## 6. Ghi chú & Giả định kỹ thuật

- **Đơn hàng âm ($O_{i,t} < 0$):** Mô hình tuyến tính không áp ngưỡng cắt dưới tại $0$ nhằm bảo toàn sự tương đương với công thức giải tích $BWE(K)$.
- **Phạm vi bao phủ của $K_M$:** Ở phương án `opt`, $K_M$ bao phủ $\tau + T_D + T_M + 1$ kỳ; ở phương án `sub`, $K_M$ chỉ bao phủ $T_M + 1$ kỳ.
- **Độ tin cậy:** Do sử dụng `seed` cố định (`2026`, `2027`, `2028`), mọi lần chạy lại trên cùng môi trường đều tái lập chính xác cùng bộ số liệu và biểu đồ.