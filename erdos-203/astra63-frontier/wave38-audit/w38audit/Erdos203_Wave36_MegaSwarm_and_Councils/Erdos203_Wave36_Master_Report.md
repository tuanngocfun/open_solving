# Báo cáo Kiểm toán Toàn diện Wave 36 (6 Chuyên gia + 3 Hội đồng Đối kháng) — Bài toán Erdős #203

**Tuyên bố phạm vi trung thực:** Bài toán Erdős #203 gốc hiện vẫn **MỞ (OPEN)**. Toàn bộ chứng minh và sổ cái số học trong gói này áp dụng nghiêm ngặt cho **mô hình phủ tuần hoàn hữu hạn** (`S = 10^24`, `python3 -B -O`, **0 bare `assert`**). Các mốc `RELEASE` (`16,652`, `10,169`, `LB = 8,841`, `2.839099`) không thay đổi.

## 1. Hướng 1 — Tổng quát hóa Định lý Ghép Thớ `(q1, q2)` có Độ dư `s >= 1` (`PASS`)

- **Bổ đề Liên thuộc An toàn Trùng đường (`u_max = T // f_min`):** Với `m = |c_{1,1}|` đường thẳng có bội phương `(m_1, ..., m_D)` trong `AG(2, q_1)`, tổng số cặp đường **khác phương** là `T = (m^2 - sum m_i^2) / 2`. Ngay cả khi các đường song song trùng nhau hoàn toàn tại điểm `P ∈ U`, mọi cặp đường **khác phương** cắt nhau tại **tối đa 1 điểm**, nên `sum_{P ∈ U} f(P) <= T`, trong đó `f(P) >= f_min(r)` đạt cực tiểu tham lam (tính lồi Schur của `sum k_i^2`, có bảo vệ `f_min == 0` khi `r <= max m_i`). Do đó `|U| <= T // f_min` là **an toàn trùng đường 100%**.
- **Kết quả quét 24 chu kỳ biên `L > 120,120` (100% `cofactor == 1`):**
  - Jamison chỉ đếm: loại `0/24`.
  - Ghép thớ `(q1, q2)` tổng quát: loại vô điều kiện **`11/24` chu kỳ**, trong đó có **5 chu kỳ kháng mật độ (`sum(1/e) >= 1`)** được kiểm chứng lại từ đầu bằng `gcd(2^L - 1, 3^L - 1)`:
    - `L = 180,180` (`n=63, sum=1.0766, s=6, r=8, u_max=3, 14+3=17 < 21`, biên `4`)
    - `L = 240,240` (`n=67, sum=1.0863, s=4, r=9, u_max=2, 17+2=19 < 21`, biên `2`)
    - `L = 288,288` (`n=60, sum=1.0040, s=3, r=11, u_max=1, 14+1=15 < 21`, biên `6`)
    - `L = 432,432` (`n=69, sum=1.0099, s=6, r=10, u_max=3, 17+3=20 < 21`, biên `1`)
    - `L = 576,576` (`n=68, sum=1.0094, s=6, r=9, u_max=3, 16+3=19 < 21`, biên `2`)
  - Cộng thêm 3 chu kỳ loại bằng mật độ (`144,144`, `648,648`, `840,840`) -> tổng **`14/24` bị loại**.
  - **Tập chu kỳ sống sót mới (`10/24`):** nhỏ nhất là **`L = 166,320`** (`n=72, sum=1.1913`, vẫn sống sót qua thử nghiệm ghép thớ 3-nguyên tố `(5,7,11)` và `(3,7,11)`), mật độ cao nhất là `720,720` (`n=99, sum=1.2490`), lớn nhất là `1,081,080` (`n=109`).

## 2. Hướng 2 — Chặn Radon–Nikodym `L^2` BBMST vs Mật độ Từng Nguyên tố `alpha_r^{max}` (`CONDITIONAL GO`)

- **BBMST `L^2` / Cauchy–Schwarz / Phương sai Martingale:** **`HONEST NO-GO`** — yếu hơn hẳn `L^∞` trên mọi biến cố hiếm `Pr[A_q] < 1/P_Q`.
- **Phát hiện phóng đại của Hội đồng 2 (`OVERCLAIM`):** Việc nhân trực tiếp toàn bộ đuôi `1.112157` với riêng `D_23^{max}/(20/17) = 0.930827` là sai mô hình (dưới tích Euler `c = 1`, riêng `q = 23` chỉ giảm `-0.3511%` xuống `2.067419`).
- **Cửa mở thực sự phá `< 2.0` (`CONDITIONAL GO`):** Sàng 78,496 nguyên tố tới `10^6` cho thấy mật độ phân hoạch `alpha_r^{max} = sum_{P^+(e(p)) = r} 1/e(p)` suy giảm theo `~1.35 / r` (`0.81 / r` với `-1 ∈ <2,3>`). Thay đồng đều `delta_r = 3/17` bằng `alpha_r^{max}` trên **toàn bộ 38 nguyên tố `r ∈ [23, 199]`** ngay cả dưới mô hình tích Euler bảo thủ `c = 1` giảm hệ số từ `1.090842` xuống `1.0133–1.0139` (`-7.05%` đến `-7.11%`), vượt ngưỡng hòa vốn `5.2648%` (`delta_crit = 0.06663040`) và kéo tổng xuống **`1.9750–1.9758 < 2.0`** (trên `q >= 23`) và **`1.9923–1.9929 < 2.0`** (chỉ trên đuôi `q >= 101`). Điều kiện cần để chốt `PASS`: chứng minh chặn giải tích cho phần đuôi `p > X` của `alpha_r^{max}` với từng `r ∈ [23, 199]`.

## 3. Hướng 3 — Kỳ vọng B0b & Đối ngẫu LP Phân tầng trên `q = {5, 7}` (`DEFINITIVE NO-GO`)

- Kiểm chứng chính xác `gcd(2^720 - 1, 3^720 - 1)` (6 nguyên tố `q=5`, cặp song song duy nhất `(61, 181)` phương `[1:1]`) và `gcd(2^1008 - 1, 3^1008 - 1)` (8 nguyên tố `q=7`, cặp song song duy nhất `(127, 2017)` phương `[1:4]`).
- Xác suất trùng đường điều kiện là `2160/10800 = 1/5` và `18144/127008 = 1/7` (`1/14` không điều kiện).
- Nhân chứng CRT đồng thời `m = 2P - 1 = 614588360875532476874340574201` (`gcd(m, 6) = 1`) thỏa `m ≡ -1 (mod p)` cho cả 14 nguyên tố. Dùng kỳ vọng B0b theo `m` phạm lỗi **đảo lượng từ (`E_m ⇏ ∀ m`)**, còn tối ưu lại đối ngẫu LP phân tầng không thể xóa chi phí toán học thực của nhánh trùng (`94%–100%` không rút gọn được).
- **Sổ cái chính thức an toàn mọi dịch chuyển giữ nguyên:** Wave 35 **`[B]` = `2071324205455341249043141 / S` (`2.071324`)**.

## 4. Lộ trình Wave 37 (`GO` / `STOP`)
- **`GO #1`:** Chứng minh chặn giải tích đuôi `p > X` cho `alpha_r^{max}` trên 38 nguyên tố `r ∈ [23, 199]` và định giá lại trên sổ cái `S = 10^24` để phá `< 2.0` một cách chặt chẽ.
- **`GO #2`:** Tấn công chu kỳ sống sót nhỏ nhất **`L = 166,320`** (và 9 chu kỳ còn lại) bằng cản trở đa thức/hình học kết hợp trên `(5, 7, 11)`.
- **`STOP`:** Dừng hoàn toàn hướng kỳ vọng B0b / LP phân tầng trên `q = {5, 7}` và hướng BBMST `L^2` trên biến cố hiếm.
