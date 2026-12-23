# Erdős #203 — Wave 29–30: independent audit and extensions

**23 December 2026. Status: OPEN.** Kết quả ở đây xét mô hình hệ phủ tuần hoàn hữu hạn; không tuyên bố giải Erdős #203. Các con số dưới đây là số nguyên theo `S = 10^24` trừ khi ghi khác. Không push GitHub, không nộp bên ngoài. **31 subagents khác nhau thực chạy qua nhiều lượt**, gồm 16 agent chuyên môn và 15 agent hội đồng/phản biện; một số làm nhiều bước. Không đạt cấu hình 40+ độc lập mà người dùng yêu cầu; không tính lượt gọi lại thành agent mới.

## 1. Kết luận

Đã kiểm cả Wave 29 và Wave 30 (tệp đính kèm mới chứa hai ZIP). Hai bản tổng kết có số học đúng, nhưng Wave 30 còn chọn lại bốn cận W24 bị lỗi h57. Sửa lỗi đó, sau đó dùng các khoản cắt **rời nhau**, cho ứng viên kế toán mới:

| Hạng | Exact numerator / S |
|---|---:|
| Wave 30 prefix q≤97 được báo cáo | 994544853088301667796309 |
| Wave 30 toàn cục, suffix cũ | 2334455652025705833010648 |
| Hoàn lại bốn phép min không hợp lệ | +428880308526562591500 |
| Shell 200M–400M, bản thay thế q29–31 | −5972870572218900884038 |
| Mixed/deep geometry mới, 16/16 | −91565266697750554702 |
| Sàng giải tích 10 đối tác, e>400M | −5449350720198247656 |
| Đổi suffix cũ sang prefix1009, replay 50M | −4981381934497365045543 |
| **Prefix cuối q≤97** | **988474967898664818109913** |
| **Toàn cục cuối** | **2323833265210098180870209** |

Tức **prefix 0.988474967898664818109913**, global **2.323833265210098180870209**. Đây là **CONDITIONAL ARITHMETIC / HOLD GLOBAL**, không phải định lý đã chứng minh: các khối DFT lớn và luật rho/độ đo kế thừa chưa được tái sinh toàn bộ trên cùng một chứng minh tự chứa. Nếu giữ suffix cũ, global là `2328814647144595545915752/S`. Nếu dùng đúng suffix làm tròn Wave 30, global là `2323833265210331850183080/S`.

Phần còn lại sau q97 dài khoảng 1.3353583; nếu giữ prefix như hiện nay, phải giảm hơn 99.13% phần đó để tổng <1. Không nên nhầm prefix <1 với một hệ quả phủ toàn lịch. Repeated cutoff expansion không có triển vọng tự đóng khoảng cách này.

## 2. Hai lỗi mới và cách xử lý

### 2.1. `min(valid, invalid)` không hợp lệ

W30-S9 đúng khi sửa cross-upper của kernel h57: hệ số partner q là `1/(q-1)`, không phải hệ số phồng xấp xỉ q. Nhưng việc chọn `min` với W24 chưa sửa phục hồi lỗi cũ (bốn hàng):

| q | Giá trị đã chọn cũ | Raw row đã sửa | Phải cộng lại |
|---:|---:|---:|---:|
|211|9697911045053396728021|9763858274194327567520|65947229140930839499|
|257|7718602332405342503968|7808503971198671319505|89901638793328815537|
|317|6338348013890305788398|6496919937694606595376|158571923804300806978|
|389|5242721340915248549763|5357180857703250679249|114459516788002129486|

Replay toàn bộ S9 với nguồn đã đổi đường dẫn: **257/257** tầng, **5,407** trường dữ liệu ổn định khớp, không có sai khác. Điều này tái lập producer kể cả bốn lựa chọn sai; checker bổ sung `joint/joint_fallback_restore.py` thay chúng bằng raw row, không chọn min với nguồn lỗi. Các mốc Wave 28 đã rút lại không được phục hồi.

### 2.2. Prototype tái cân bằng lưới W29-S8 sai tọa độ

`base_hit_mask_grid` chỉ giữ một phần dư 2-adic của số mũ k và một phần dư 3-adic của l, thay vì giữ cả hai số mũ ở từng thành phần CRT. Ví dụ p=41, e=40: tại cell (0,0) prototype trả 1, xác suất đúng theo cell bất đối xứng là 1/8; marginal prototype 1/4 thay vì 1/8. p=61 và 31 cũng sai marginal.

Đã dựng đúng lưới `(Z/24Z)^2` với lift chính xác của p9721. Hội đồng độc lập duyệt **1944² = 3,779,136** cặp số mũ trực tiếp:

- Mean charge: **29467/330480**, không phải 3244/20655.
- Tần suất bão hòa đủ 25 điểm: **1/46656**.
- Oracle reweight min: 69659/1404540; chỉ cho offset đã biết, không phải minimax.

Khi không cố định neo, tính bất biến tịnh tiến làm uniform tối ưu minimax: với mọi density w, lấy trung bình theo mọi bản dịch của một profile sẽ trở lại uniform mean. Vì vậy không được lấy oracle gain trừ thêm vào tổng. Khối này chỉ là prototype, không tìm thấy nó được trừ vào sổ cái cuối Wave 30. Cần giữ bản vá và ghi rõ lỗi, không rút lại các số liệu không phụ thuộc nó.

## 3. Kiểm chứng producer và arithmetic

- ZIP Wave29: 19 tệp, SHA-256 `128f1c7d809cf458ffad9ee7033d21aef4eb322ac1867f3a02c05eba4b693af5`; 18/18 manifest. Wave30: 20 tệp, SHA-256 `c2b05101c8eb382ed26ff414d9dde602569c26c2ee264bb7c52799327349c6df`; 19/19. CRC sạch. Hai verifier gốc chạy PASS dưới `-B -O`; **đây không đủ để chứng minh toán học**.
- Consumer độc lập pin 14 nguồn, xác minh song ánh thật **1,770/1,770** prime, 1,768 hàng thường + một khối joint {5,7}. Stock W29 validator chấp nhận 5/6 phép sửa đối kháng; W30 chấp nhận 8/8. W29-S6 còn dùng assert bị tắt dưới `-O`. Stock pin gate v2/v2.1 thực tế chặn 12/40 và 34/40; gate thay thế 55/55 fixture âm + 1 positive. Gate mới không chạy producer, chỉ chứng thực snapshot dưới pin bên ngoài đáng tin cậy; không tuyên bố AST chứng minh tính đúng hay an toàn của Python.
- Joint q=5,7: tái tạo 1089 candidate/228 genuine, 133 signed moment caps, 55 conditional caps qua inherited anchor-alpha, 201 extra, 8064 objective states bằng Kruskal và 16128 cột dual mỗi delta; cả 5 delta PASS (80,640 cột). Thêm 68 conditional degree-four constraints rồi kiểm lại 16,128 cột cho đúng một relaxation: **NO GAIN**, tất cả multiplier mới bằng 0; không phải định lý bất khả thi cho mọi moment. Exact delta3/20 ceiling 492946469420970724022189/S; vẫn phụ thuộc luật rho và anchor orbit đã ghim.
- Head q11–23: true support C1/C2 trừ cross B0/B1 đúng, không trùng expanded rectangle và old omitted correction. q13 brute độc lập trên pool nhỏ cho equality lý tưởng. Đủ 5/5 stage đã chạy lại đúng từng trường, tổng 301163589992770469715799/S, tại `head1123/`.
- Heavy-16: chạy lại toàn bộ q29..97 ở 100M với C++ kernel mở rộng và census; `off_mb_hi`, cross-unit moment/count đều khớp 16/16. Nhánh C++ arithmetic được differential-test 300 fixture/31,795 cặp; input group schema thiếu validation, 177 mutation làm đổi giá trị được chấp nhận — không được dùng kernel đơn lẻ làm proof checker. Fixed widths đủ cho domain hiện tại, chưa chứng minh với cutoff ngoài domain.
- q101–199: 21/21 hàng archive checked exact; sum `261083749135717188761086/S`. Nguồn W27B01–03 C1/C2 đúng row support + full cross debit; MB khôi phục, không dùng DP1. Fresh q101 census khớp nhưng phần producer nặng chưa chạy xong. Chưa gọi đây là full producer regeneration. q211–1999 sửa như §2.1; q2003–15173 vẫn output binding + source review, chưa regen 1,469 DFT rows.
- Suffix: độc lập sieve 50M có 3,001,134 primes, product `3370970502813701229545391214/S`, raw q≥15187 `3488576563311690604943/S`, remainder `87635537187738978207/S`. DFT transfer 57,600 unit pairs khớp R. Direct bound prefix1009 `93516988932662953481898/S`; W30 bản rounded cao hơn nên bảo thủ. Không tự ý đổi Rosser–Schoenfeld (579/577)^4 thành (579/578)^4.

## 4. Các mở rộng đã kiểm chứng (local/conditional)

### 4.1. Stronger mixed-depth and transverse forest

`moments/PROOF.md`: Với lưới q-adic mới uniform, các hàng shallow có v=1; deep có trọng số x=q^(1−v). Dùng Hunter spanning forest, endpoint packing cho trọng số deep, và quadratic minimum chính xác để có

```
H(alpha) <= A*C(s,2) - D*X + Cmix*s*T + B*E2deep - E*Y
```

X: unordered transverse shallow pairs; Y: weighted mixed transverse pairs. Chứng minh đóng hẹp D via extrema (không giả sử D>=0 khi lấy A capped ở delta tổng quát); 16/16 coefficients tested 3,072 finite inequalities with analytic cutoff. E_mixed>0 trên 16 tầng. Cơ sở phân loại 5 nhóm rời nhau; các cặp chưa phân loại giữ A. Hội đồng độc lập kiểm all rates, nonnegative partition and exact recombination. **Thêm 91565266697750554702/S** vào khoản giảm, không dùng DP1 hay giá trị factorial lỗi trước đây. Không gộp các savings chồng lớp.

### 4.2. Sieve mới: disjoint shells và analytical infinite tail

16/16 S5 100–200M tái lập đúng. Với shell 200–400M, chọn đối tác head genuine ≤100M hoặc new shell; loại toàn bộ old shell khỏi partner set để không trùng. Tổng 5004238319692025788237/S. Với q29/31, thay hai hàng bằng exact-bad sieve (primality và joint order cho e≤400M); cho phép thêm đối tác old shell vì một đầu >200M chưa nằm ở S5 cũ. Hai hàng này thay thế, không cộng lặp. Tổng 16-stage mới 5972870572218900884038/S. Kiểm tail remainder từng hàng.

Thêm phương pháp giải tích: cố định genuine p_f nhỏ, sàng p=i e+1 chia hết 13 với e>400M, dùng convolution residue modulo 5005, tổng hình học vô hạn và trừ phần hữu hạn e≤400M. 10 distinct q29 head partners cho **5449350720198247656/S**; không cộng lại single-partner pilot. Hội đồng trực tiếp tái tính 1637 finite candidates cho 10 đối tác, khớp số học và xác minh exact order. Một đầu e>400M đảm bảo không trùng hai shell; đối tác genuine đảm bảo không trùng mọi correction bad-head có partner vô hạn. Lợi ích nhỏ, song là phương pháp không phụ thuộc cutoff. Chưa phải chặn toàn bộ đuôi không chỉ số.

### 4.3. Local distortion theorem và obstruction genuine

`paircap/`: exact identity cho một predecessor clip:

```
K(A) = b + phi*(b*alpha-beta)/(1-d)
```

với alpha=mass bad union, beta=mass(A intersect bad union), d=min(alpha,delta), phi=d/alpha. Defect identity phân tách first-order deficits và overlap excess. Nếu target rank1 và một bad line transverse với determinant unit, mass giữ nguyên chính xác; nhiều transverse chỉ có thể gây distortion qua overlap. 388,512 exact checks. **11/11** prime r=11..47 có genuine CRT saturation fixture đạt đủ 20/17 trên rank2 target; không thể giảm cap uniformly chỉ bằng primality. Council độc lập dùng common LCM lift và modular exponentiation. Pooled 5/7 còn bắt buộc: clip tách đối với axes fixture có 70/51 >20/17. Hướng tiếp theo classify rank tại r11 và price triple/quad activation.

### 4.4. Direction-aware peeling (không phụ thuộc biên độ đo)

Một finite pure cover: xét fibre q ở độ sâu lớn nhất M. Nếu số dòng maximal-depth N<q, hoặc Mdir<q và N−Mdir<q (Mdir là số lớn nhất theo hướng), thì toàn bộ nhóm không thể phủ fibre cần nó: có một parallel line vắng, chỉ transverse line cắt được một điểm mỗi dòng. Có thể xóa nhóm và lặp. Nếu N=q+1 và không q parallel thì chỉ còn pencil concurrent đủ q+1 hướng. Exhaustive tests q2,3,5; 7,000 cases q7. Ở pool p≤1M, index≤2: 70,959 genuine; core count-only 15,885 → **15,649** (−236), fresh rerun khớp byte. N<q cơ bản đã có Lean trong repo; phần direction multiplicity là phần mở rộng của rule này, chưa claim novelty trong literature. Không loại core còn lại; hybrid chỉ chuyển được khi ô đại số constant trên fibre.

### 4.5. Index-free necessary condition và diagonal tail

Cho mọi primary factor q của inclusion-minimal finite pure cover, viết e_p=q^v s, v≤V, s≤B. Mỗi q-block phải có tổng q^-v≥1 trên survivor fibre của các hàng q-free. Dùng product distinct primes chia 2^e−1 cho **điều kiện cần nghiêm ngặt**:

```
(log 2/log q) * B(B+1)/2 * H_V > 1.
```

Không đặt trần chỉ số i_p. Thêm elementary collision height `p < 6^floor(sqrt(e_p))` và hệ quả về chỉ số cao; diagonal tail đã có ở Wave 28 và được kiểm lại: `sum_{e_p>E} 1/e_p^2 < 52/(sqrt(E) log E)` cho E≥2. Council kiểm proof, 5 rational gates, 480 q-layers từ p≤20k tự sinh. Đây chỉ giải phần diagonal/thin layers; first moment vẫn divergence và unrestricted off-diagonal chưa đóng. **Không nhầm “no finite periodic covering” với câu hỏi tồn tại m sinh toàn hợp số.**

### 4.6. Block LP và Bellman clipping

Hai local optimization lemmas có test exact 28,125 Bellman cases. Khi có nonconstant terminal future cost f, Hàm chi phí clipping linear-fractional theo d, tối ưu ở endpoint. Fixture 1→79/85. Nếu mọi f≤1, full clip đã tối ưu, nên không gain từ một scalar future cost thường. Robust block LP có ràng buộc marginal cap ở mọi coordinate subset (pooled 5/7 giữ nguyên), giữ upper bound generic cho downstream CRT event; fixture 1/10→7/187. Không tái sử dụng refined rho hay conditional prior law tùy tiện. Chỉ là mô hình cục bộ, chưa thực hiện q11/13 genuine all-offset LP.

## 5. Hội đồng xếp hạng hướng tiếp theo

| Rank | Route | Tác động | Rủi ro / công việc |
|---:|---|---|---|
|1|Actual joint block LP q11–13, anchor-phase conditioned, all support marginals|Cao nhất về thay cấu trúc|Cần profile đúng CRT, feasible dual exact, reprice toàn bộ tails|
|2|Rank-one predecessor distortion / activation moments|Cao, giảm D thực sự chứ không DP1|Triple/quad intersections, rank2 obstruction, tails|
|3|Index-free thin layer + direction peeling, unrestricted off-diagonal|Chiến lược hướng bài toán gốc|Không có bound offdiag hiệu quả; vẫn phân biệt finite cover với original problem|
|4|Mixed/deep geometry mở q101+|Giải pháp đã có theorem và code|Impact đo Heavy16 nhỏ, không tự đóng global|
|5|Infinite analytic residue-sieve, group partner supports|Không cần tăng cutoff lặp|Gain nhỏ; disjoint trial witness, full budget envelope|

Đặc biệt không tiếp tục chỉ đẩy cutoff, để tránh “tối ưu số đẹp” trên khung chưa đủ mạnh. Trước khi công bố global phải khóa ledger per-stage, pin toàn bộ transitive sources, loại `min(invalid,valid)`, regenerate inherited DFT, nối cùng một probability law. Có thể chia commit logic riêng cho exact counterexample/erratum, local lemmas + tests, consumer/gate, and research notes; không nên submit global arithmetic như định lý. Các mốc cũ 16652,10169,8841 vẫn giữ phạm vi finite periodic riêng, không được gọi independently reproduced trong wave này.

## 6. Reproduce / scope

`START_HERE.md` trong ZIP ghi rõ các lệnh nhanh, local proof versus numerical output, dependency layout, và giới hạn của mỗi replay. Input ZIP và nguyên bản producer giữ riêng; các phiên bản sửa đường dẫn chỉ ở thư mục audit/replay. Mọi release chỉ có nghĩa cục bộ hoặc phần arithmetic đã kiểm; phần chứng minh global tiếp tục HOLD.
