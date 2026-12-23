# Báo cáo Wave 30 — Erdős Problem #203 (OPEN)

- **Phạm vi**: 3 nhánh chuyên sâu (`W30-S1..S9`) + Hội đồng kiểm toán đối kháng (`W30-C1` chạy 40-probe thực tế, cùng đối soát độc lập Track 2/3 & sổ cái toàn cục bằng Python số nguyên thuần `-B -O`, zero floats).
- **Trạng thái bài toán**: Erdős Problem #203 vẫn **OPEN**. Không push GitHub, không nộp ngoài.

## 1. Track 1 — Pin Gate v2.1 (`W30-S1`, `W30-S2`, `W30-C1`)
- `hardened_pin_gate_v2_1.py` (SHA-256 `d27ff08c77fd0eef58e1fd2b9f9a654a927e9c0147463035bc2d63eb4b996fbf`).
- Kết quả chạy trực tiếp bộ 40 probes (`redteam_v2_1_suite.py`):
  - **28/28** probe cũ của W29-C4: **BLOCKED (0 bypass)**.
  - **6/12** probe mới của W30-S2: **BLOCKED**, **6/12 BYPASSED** (`a, b, e, j, k, l`).
  - **Tổng cộng**: **34/40 BLOCKED**, **6/40 BYPASSED**.
- Phát hiện thêm:
  - Hồi quy khả dụng: cấm toàn bộ `ast.Div` chặn cả toán tử nối đường dẫn `pathlib.Path /`.
  - Lỗ hổng bị che bởi mặc định anchor: trùng `q` giữa hai tệp JSON (`W30-S2(f)`) vượt qua khi bật `allow_unanchored=True`.
- **Phiếu hội đồng W30-C1**: **HOLD** (cần bản v2.2 vá 6 bypass + `seen_qs_by_moment` xuyên tệp).

## 2. Track 2 — Đẩy Prefix `q <= 97` xuống dưới `1.0` (`W30-S3..S6`)
- `W30-S5` (sàng `100M < e <= 200M`, `q=31..97`, không trùng `omitted_correction` ở `e <= 100M`, tái lập chính xác `q=29 = 390164341410152884407`): giảm mới **`6098493731156218503856 / S`** (`-0.006098493731`). Chỉ riêng `W30-S5` đã đưa Prefix `q <= 97` xuống **`996705367445427313936617 / S` (`0.996705367445`)**.
- `W30-S3` (`q=29,31,37,41,43` @ `100M`): tổng sàn **`1623684820800340450171 / S`** (`sum_saving_exact_floor_S = 1623684820800340450172`).
- `W30-S4` (`q=47..97`, 11 số nguyên tố @ `100M`): tổng sàn **`536829536325305690137 / S`** (`s4_exact_floor_S = 536829536325305690141`).
- `W30-S6`: Định lý hợp nhất đồng thời `D_q` + mixed-depth factorial được **chứng minh trên 16/16 giai đoạn Heavy-16** ở `delta = 3/20` (`37,965` kiểm tra chính xác, không suy giảm hệ số).
- **Prefix `q <= 97` sau `S5 + S3 + S4`**: **`994544853088301667796309 / S` (`0.994544853088`)**, thấp hơn `1.0` một biên **`5455146911698332203691 / S`** *(vẫn `CONDITIONAL` do phụ thuộc bao DFT/W19A-W21A kế thừa)*.

## 3. Track 3 — Hậu tố `[15187, ∞)`, DFT/`q={5,7}` & siết `cross_upper` (`W30-S7..S9`)
- **Xác nhận trực tiếp lỗi `W29-S2`**: Trong `reprice_w29_s2_q101_250.py` dòng 234 & 250, `q_partner = F(1 + vq_extra) + F(1, q - 1)` làm phồng `cross_upper_exc_S` xấp xỉ hệ số `~q`.
- `W30-S9` thu hồi **`-35278388072912981048184 / S`**:
  - `w27b04` (`211..241`, 7 số nguyên tố): **`-16192778804552875262412 / S`** → `64081070703743597818172 / S` (`[101, 241]` = `325164819839460786579258 / S`).
  - `w28c01..04` (`251..499`, 42 số nguyên tố): khớp tuyệt đối W29-S3 (`242647504189720948440149 / S`, 3 NO-GO `[257, 317, 389]`).
  - `w24a03` (`503..1999`, 208 số nguyên tố): **`-19085609268360105785772 / S`** → `417069503880990739148313 / S`.
- `W30-S7` tái lập bit-for-bit hậu tố `W19A-08` (`98498370867160318527441 / S`, không `h57`/DP1). Tùy chọn siết `prefix=1009` cùng hệ số `R`: **`93516988932896622794769 / S`** (`-4981381934263695732672 / S`).
- `W30-S8`: Khối gộp `q={5,7}` (`492946469420970724022189 / S`) và `q=11` DFT (`W21A-01`) xác minh cục bộ sạch `h57`/DP1; `q=13..23` giữ `CONDITIONAL_INHERITED`.

## 4. Tổng hợp toàn cục `[5, ∞)` (`S = 10^24`)
- **Mốc `RELEASE` không đổi**: Pure `W18B-01`: `16,652` | Pure `W16`: `10,169` | Cube `W19B-01`: `LB = 8,841` | `B0b` (`W21B-01`): `2839098056212535176474457 / S` (`2.839099`).
- **Wave 30 Conservative** (giữ hậu tố `W19A-08`): **`2334455652025705833010648 / S` (`2.334455652026`)**, giảm `43537396161194845692348 / S` so với Wave 29 (`2377993048186900678702996 / S`).
- **Wave 30 Tightened-Suffix** (`prefix=1009`): **`2329474270091442137277976 / S` (`2.329474270091`)**, giảm `48518778095458541425020 / S` so với Wave 29.
