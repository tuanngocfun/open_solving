# Báo cáo Wave 29 Mega-Swarm & Council Swarm — Erdős Problem #203

**Trạng thái bài toán:** Erdős Problem #203 vẫn **OPEN**. Không push GitHub, không nộp bên ngoài. Toàn bộ số học sản xuất dùng số nguyên thuần ($S = 10^{24}$), không dùng float, kiểm chứng bằng `python3 -B -O`.

**Quy mô Wave 29:** **15 subagents mới** (10 Phase 1 Specialists + 5 Phase 2 Independent Councils), nâng tổng tích lũy qua các đợt lên **200 subagents**.

---

## 1. Các mốc `RELEASE` giữ nguyên (Tier A — Tách biệt Pure và Cube)

| Hạng mục | Giá trị chính xác | Phán quyết |
|---|---|---|
| Pure `i_p <= 2` Repaired Path I (`W18B-01`) | `16,652` | **RELEASE** |
| Pure `i_p <= 3` Path G (`W16`) | `10,169` | **RELEASE** |
| Unconditional Cube `225k + p=37` (`W19B-01`) | `LB = 8,841` | **RELEASE** |
| Zero-New-Assumption Global `B0b` (`W21B-01`) | `2839098056212535176474457 / 10^24` (`2.839099`) | **RELEASE** |

---

## 2. Phán quyết của 5 Hội đồng Phản biện (Phase 2 Council Swarm)

1. **W29-C1 (Joint-Law & Support Kernel Council):**
   - **Phân xử xung đột W29-S1 vs W29-S2:** **W29-S2 thắng, bác bỏ W29-S1.** Đọc trực tiếp mã nguồn cho thấy `w27b01..03` (`101..199`, 21 prime) **sạch lỗi `h57`** ở D2+ (gọi `w21.compute_pos_gcd_modelb_lo` + `w21.compute_cross_c1c2_hi_S`), nhưng vẫn mang lỗi **DP1** (`compute_sxs_modelb_dp1_exact`). Chỉ `w27b04` (`211..241`, 7 prime) và `w28c01` (`157, 167` retry + `251..293`) gọi hàm `w22c` lỗi `h57`.
   - **Xác nhận `w24c01/02` (1.469 prime `2003..15173`):** Mã C++ DFT-ball tách 4 trạng thái `{5, 7}` tường minh — **không có lỗi `h57`**, việc bỏ đuôi $C_{\rho,\text{tail}} - \frac{3}{20} C_{35,\text{tail}} \ge 0$ là bảo thủ chặt.
   - **Xác nhận `cross_ub30` (W29-S3):** Đúng chiều bất đẳng thức cả khi $d > \mathrm{DMAX}$ và $v_5, v_7 \ge 2$, miễn `E_q_S` tính ở đúng cutoff `30M`.
2. **W29-C2 (DP1 & Distortion Bound Council):**
   - **RELEASE** bác bỏ DP1 (tái lập `q=29, 31, 439`), rollback Heavy-16 (`+9638728319376418535957 / S`), và định lý âm tính của W29-S7 (`k_sat(r)` lấp đầy `delta = 3/20` bằng prime thật cho mọi `11 <= r <= 47`, không có vật cản số học).
   - Xác nhận không còn rò rỉ DP1 trong các trường Model B của `w28b01..b04`, `omitted_correction.py`, `tail_sieve.py`. Khối `{5, 7}` dùng $D = 20/17$ **chỉ hợp lệ dưới pooled clipping** (không phải cắt độc lập từng tọa độ $5$ và $7$).
3. **W29-C3 (Factorial & Profile LP Geometry Council):**
   - **Phát hiện lỗ hổng lời văn trong `geometry/PROOF.md`:** Khẳng định $D_q \ge 0$ suy ra từ cận `C` bị chặn là **sai** với $\delta$ tổng quát (phản ví dụ ở $\delta = 4/5$, $q=11, 29$). Tuy nhiên ở $\delta = 3/20$ thì $0 < D_q \le C_2/2$ và `uncap_fail_n = []` đúng trên toàn bộ Heavy-16 (`q=29..97`) và `q=7..23` → phải ghi rõ giả thiết $D_q \ge 0$.
   - **RÚT LẠI đề xuất ROI `expanded_base` của W29-S8:** Khoản tiết kiệm bị HOLD `13587279019643413542757 / S` trên hình chữ nhật `Amax=24, Bmax=16` **đã được thu bằng `B0/B1` đúng** bên trong `expanded_review/head_correct_joint_reprice.py` (`301163589992770469715799 / S`). Trừ thêm sẽ tính trùng hai lần.
4. **W29-C4 (Gate, Provenance & Reproducibility Council):**
   - Phán quyết **`CONDITIONAL`** cho `hardened_pin_gate_v2.py`: chặn được **10/28** phép thử tấn công, nhưng để lọt **18/28** (trong đó có các lỗ hổng P0: CLI `main()` bỏ qua kiểm tra ngữ nghĩa v2, `exec`/`eval`/`__import__`/`getattr`, `ast.Div`, `if True: raise`, `float('0.5')`, lệch `DMAX`/`SCALE_S` giữa AST mã nguồn và JSON).
5. **W29-C5 (Final Verdict & Release Council):**
   - **Phát hiện thiếu đuôi vô hạn `[15187, ∞)`** = **`98498370867160318527441 / S`** (`0.098498370867`) trong tổng tạm 7 dải 1.770 prime, và sửa lỗi chép thiếu `+5102200000000000000` để ra con số chuẩn xác **`2279494677319740360175555 / S`** (`[5, 15187)`) + **`98498370867160318527441 / S`** (`[15187, ∞)`) = **`2377993048186900678702996 / S`** (`2.377993048187`).

---

## 3. Sổ cái Đối soát 1.770 Prime + Đuôi `[15187, ∞)` (`S = 10^24`)

| Dải `q` | Số prime | W24 Baseline (`×S`) | Wave 29 Same-Law (`×S`) | Chênh lệch (`W29 - W24`) | Trạng thái |
|---|---:|---:|---:|---:|---|
| `[5, 7]` | 2 | `492946469420970724022189` | `492946469420970724022189` | `0` | `CONDITIONAL` (kế thừa W23C-02) |
| `[11, 23]` | 5 | `323541616417217271339460` | `301163589992770469715799` | `-22378026424446801623661` | `CONDITIONAL` (W29-S6 `C1/C2`) |
| `[29, 97]` | 16 | `408067225384673850371894` | `208693801762842338702485` | `-199373423621831511669409` | `CONDITIONAL` (W29-S5 MB + omitted + `q=29` sieve) |
| **`q <= 97` (Prefix)** | **23** | `1224555311222861845733543` | **`1002803861176583532440473`** | `-221751450046278313293070` | **`CONDITIONAL`** (còn vượt `1.0` đúng `0.002803861177`) |
| `[101, 241]` | 28 | `355557862288613551200970` | `341357598644013661841670` | `-14200263644599889359300` | `HOLD` (21 `EXACT_REPAIRED` + 7 `17/20` upper) |
| `[251, 499]` | 42 | `252332413341329575799855` | `242647504189720948440149` | `-9684909151608627359706` | `HOLD` (39 `cross_ub30` + 3 NO-GO `[257,317,389]`) |
| `[503, 1999]` | 208 | `415139366579430360785288` | `436155113149350844934085` | `+21015746569920484148797` | `HOLD` (`min(17/20, W19A-03)`) |
| `[2003, 15173]` | 1.469 | `256530600160071372519178` | `256530600160071372519178` | `0` | `CONDITIONAL` (`W24C-01/02` sạch `h57`) |
| **Tổng hữu hạn** | **1.770** | `2504115553592306706038834` | **`2279494677319740360175555`** | `-224620876272566345863279` | Chưa gồm đuôi vô hạn |
| `[15187, ∞)` | ∞ | `98498370867160318527441` | `98498370867160318527441` | `0` | Kế thừa W24 |
| **TOÀN CỤC `[5, ∞)`** | **1.770 + ∞** | **`2602613924459467024566275`** | **`2377993048186900678702996`** | **`-224620876272566345863279`** | **`CONDITIONAL`** (`2.377993048187`) |

- **Mốc lịch sử bị `RETRACT`:** W28 reported `2369333178332402872563327`, C04-corrected `2367895521132569019060575`, và mọi mốc `0.9899…`, `2.30…`, `2.32…`.
- **Mốc lịch sử `HOLD`:** W24 `2602613924459467024566275`, DP1-fallback `2381863541582190891440988`.

---

## 4. Ưu tiên Wave 30 (từ Council C3, C4, C5)

1. Vá **P0/P1** cho Hardened Pin Gate **v2.1** (buộc CLI chạy kiểm tra ngữ nghĩa v2, chặn `exec/eval/div`, khóa cứng `DMAX`/`SCALE_S` AST vs JSON).
2. Tái chứng nhận độc lập bao DFT `W19A/W21A` và đuôi vô hạn `[15187, ∞)` (`98498370867160318527441 / S`).
3. Chạy lại hình học giai thừa có hướng (`W29-S7`) ở cutoff **`100M`** trên Heavy-16 và mở rộng sàng đuôi `100M..200M+` cho `q=31..97` để ép tiền tố `q <= 97` (`1.002803861177`) xuống dưới `1.0` một cách hợp lệ.
4. Sửa đúng `B0/B1` trực tiếp cho `w27b04` (`211..241`), `w28c01..04` (`251..499`), và `w24a03` (`503..1999`) để thu hồi khoản tăng bảo thủ (`+21015746569920484148797` ở `503..1999`).
5. Rà soát chứng minh hợp nhất đồng thời `D_q` (hướng) + `factorial/` (độ sâu hỗn hợp).
