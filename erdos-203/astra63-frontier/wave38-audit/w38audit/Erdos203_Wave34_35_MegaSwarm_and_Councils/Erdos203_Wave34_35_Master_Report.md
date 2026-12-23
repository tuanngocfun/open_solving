# Báo cáo Kiểm toán Toàn diện Wave 34–35 — Bài toán Erdős #203

**Tuyên bố phạm vi trung thực:** Bài toán Erdős #203 gốc hiện vẫn **MỞ (OPEN)**. Toàn bộ các chứng minh loại trừ và sổ cái số học trong gói này áp dụng nghiêm ngặt cho **mô hình phủ tuần hoàn hữu hạn** (`S = 10^24`, số học nguyên/`Fraction` chính xác, chạy dưới `python3 -B -O`, **0 bare `assert`**). Các mốc `RELEASE` (`16,652` W18B-01, `10,169` W16, `LB = 8,841` W19B-01, `2.839099` W21B-01) được giữ nguyên tuyệt đối.

## 1. Hướng 1 — Bẻ gãy hoàn toàn `L = 120,120` bằng Định lý Ghép Thớ 2-Nguyên tố `(11, 13)` (`PASS`)

- **Kết quả âm trên một nguyên tố đơn `AG(2, 13)` (`PASS`):** Bằng CP-SAT (`0.994s`) và kiểm chứng đa thức chính xác, tồn tại một họ **25 đường thẳng** trong `AG(2, 13)` (13 phương, thiếu phương `(1, 1)`, `max_mult = 3`) phủ kín **169/169** điểm với hệ số `[X^12 Y^12] ≡ 0 (mod 13)` và đa thức rút gọn theo `(X^13 - X, Y^13 - Y)` đồng nhất bằng `0`. Do đó hình học affine một nguyên tố `q = 13` **không thể** loại trừ `L = 120,120`.
- **Chứng minh ghép thớ 2-nguyên tố `(11, 13)` loại trừ vô điều kiện `L = 120,120` (`PASS`):**
  - Tính trực tiếp `G = gcd(2^120120 - 1, 3^120120 - 1)` (`531` bit, `160` chữ số) và phân tích thừa số hoàn chỉnh với **cofactor = 1**, thu được chính xác **55 số nguyên tố `p > 3`**.
  - Phân hoạch theo `(11 | e, 13 | e)`: `|c_{0,0}| = 15`, `|c_{1,0}| = 15`, `|c_{0,1}| = 14`, `|c_{1,1}| = 11`, **0 ngoại lệ** (`v_11(e) = v_11(p-1) = 1`, `v_13(e) = v_13(p-1) = 1`).
  - Mọi `p ∈ c_{1,1}` xác định đúng một đường thẳng affine trên cả `AG(2, 11)` và `AG(2, 13)`, với số phương của `c_{1,1}` trong `AG(2, 11)` là `D = 7 >= 2`.
  - Chu kỳ con `L / 143 = 840` (`c_{0,0}`, 15 nguyên tố) có `sum(1/e_p) = 0.788095 < 1` và bóc tách Jamison về còn duy nhất `p = 5` (`1/4 < 1`), nên tồn tại lớp ghép chưa phủ mod `840`.
  - Trên khối `AG(2, 11) × AG(2, 13)` tương ứng, với mọi điểm `P ∈ U ⊆ AG(2, 11)` chưa bị phủ bởi `c_{1,0}`, thớ `{P} × AG(2, 13)` có tối đa `14 + 11 = 25 = 2·13 - 1` đường thẳng. Định lý Jamison buộc toàn bộ 11 đường của `c_{1,1}` phải đi qua `P`. Vì `D(c_{1,1}) = 7 >= 2`, suy ra `|U| <= 1`. Phủ thêm 1 đường qua `U` cho `15 + 1 = 16 < 21 = 2·11 - 1` đường phủ kín `AG(2, 11)` — **MÂU THUẪN**!

## 2. Hướng 2 — Prototype Độ đo Biến dạng Động BBMST & Cổng chặn `< 2.0` (`HONEST NO-GO`)

- **Hiệu chỉnh tiền đề:** Bánh xe cố định `M = 385` **có lợi** (giảm mô-men bậc nhất thô `-19.4%` đến `-46.9%` so với `M = 1`; `M = 5005` giảm thêm `-34.06%` cho `q = 19`).
- **Rào cản gốc chặn `< 2.0`:** Hệ số biến dạng đồng đều trường hợp xấu nhất `D_r = 20/17` trên toàn bộ dải nguyên tố nhỏ (`q <= 199`). Ngay cả dưới tích Euler tối thiểu `prod_{5 <= q < 211} (1 + (20/17 - 1)/q) = 1.215923` (riêng `{23..199}` là `1.090842`), việc xóa 100% các nguyên tố tiền nhiệm lẻ `p = 131, 239, 191` (`-0.023832`) hay thậm chí xóa 100% toàn bộ `q = {13, 17, 19}` (`-0.140836`) vẫn cho `(2.071324 - 0.140836) × 1.090842 = 2.105857 > 2.0`.
- **Kết luận kỹ thuật:** Để phá `< 2.0`, bắt buộc phải thay chặn đồng đều `D_r = 20/17` trên `q >= 23` bằng chặn Radon–Nikodym trung bình/có điều kiện (`D_r -> 1`), không thể đạt được bằng tinh chỉnh cục bộ `delta_q` hoặc LP trên `q <= 19`.

## 3. Hướng 3 — Đóng toàn bộ Lỗ hổng Kiểm toán Wave 34 & Chốt Sổ cái Wave 35 (`S = 10^24`)

### Phán quyết của Hội đồng 2 về Trùng dịch chuyển (`[B]` vs `[A]`)
Trong LP `k`-profile ghép cặp `q = {5, 7}`, hai cặp đường song song `(61, 181)` mod 5 và `(127, 2017)` mod 7 có thể **trùng nhau thành 1 đường (`k_sigma = 1`)** khi `m ≡ -1 (mod 61·181·127·2017)` với `gcd(m, 6) = 1` (nhân chứng dương nhỏ nhất: `m = 5656503037 ≡ 1 mod 6` và `m = 16969509113 ≡ 5 mod 6`). Chặn an toàn `min(k_s, 1)` làm giảm `71.91%` mức tiết kiệm của nhánh `[A]`. Do đó Hội đồng 2 chốt:
- **Sổ cái chính thức Wave 35 an toàn mọi dịch chuyển (`[B]` — `PASS`):**
  - `q = {5, 7}` (`min(k_s, 1)`): `484291564834747544920862 / S` (`0.484292`, giảm `-1335705550239499258695 / S` so với W33)
  - Prefix (`q <= 97`): `959167631323073301264047 / S` (`0.959168`)
  - Tail (`q >= 101`, trải lập trực tiếp 50M `k = 5, delta_suf = 37/100, R_RS = (579/577)^5`): `1112156574132267947779094 / S` (`1.112157`, giảm `-13423265464021957947133 / S` so với W33)
  - **Tổng Toàn cục Wave 35 `[B]`:** **`2071324205455341249043141 / S` (`2.071324`)** (`-10.8661%` so với W30).
- **Sổ cái có điều kiện `[A]` (`CONDITIONAL`, chờ chứng minh tránh trùng dịch chuyển):** **`2067905210950661175184419 / S` (`2.067905`)** (`-11.0132%` so với W30).

### Chốt Phép co chiếu `q = 3` & Định lý Họ Cấu trúc
- **Phép co chiếu `q = 3` (`PASS` số học):** `HNF = ((1530900, 0), (0, 1224720))`, `SNF = (306180, 6123600)`, `det = 1,874,923,848,000 = 306,180 × 6,123,600`, `v_2 = 6` (chỉ số `64 = 2^6` trong `(Z/16Z)^2`), sắc hơn `306,180x` so với `lcm`.
- **Định lý Họ Cấu trúc Không Giới hạn Chỉ số (`PASS`):** Loại trừ vô điều kiện về `0` cho 15 vũ trụ vượt ngưỡng 35k, kiểm chứng trực tiếp cofactor = 1 cho các mốc tiêu biểu `P_17# = 510,510` (36 nguyên tố) và `L = 330,330` (31 nguyên tố, `max_e = 330,330` gấp `9.4x` mốc 35k).
