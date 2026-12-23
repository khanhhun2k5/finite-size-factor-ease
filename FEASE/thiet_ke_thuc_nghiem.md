# Thiết kế thực nghiệm cho bản sửa

Bản thảo: *Finite-Size Effects of Factor Removal on Extremal Dependence in Financial Networks*
Tạp chí đích: Physica A
Trạng thái: bản nháp ngày 23/12/2026, chưa chạy thí nghiệm nào ngoài phần thử nghiệm ở Phụ lục A

## 1. Câu hỏi trung tâm

> Khi nào việc trừ nhân tố ước lượng từ chính panel làm sai lệch phụ thuộc đuôi, và tỷ số λ = q(u)/p có dự đoán được mức sai lệch đó trên dữ liệu thật không?

Mỗi thí nghiệm dưới đây phải trả lời một phần của câu hỏi này. Phân tích nào không góp phần trả lời thì chuyển sang supplement hoặc bỏ (mục 6).

| Mã | Câu hỏi | Điểm phản biện | Ưu tiên | Vị trí |
|---|---|---|---|---|
| E1 | Các đường cong có chồng khít theo λ không? | M8 | Bắt buộc | Bài chính |
| E2 | Dự đoán còn đúng khi tải không đều và PCA được ước lượng không? | M1 | Bắt buộc | Bài chính |
| E3 | Hướng nhân quả mất đi thế nào khi λ tăng? | M3 | Bắt buộc | Bài chính |
| E4 | Hiệu ứng có xuất hiện trên cổ phiếu thật không? | M1, M5 | **Cao nhất** | Bài chính |
| E5 | Biến động chung giải thích được bao nhiêu? | M5 | Bắt buộc | Bài chính, ngắn |
| E6 | Phép kiểm hướng có đủ lực không? | M4 | Bắt buộc | Bài chính, ngắn |
| E7 | Cấu trúc ngành có vượt các đối chứng đơn giản không? | M6 | Nên có | Supplement |
| E8 | Thứ tự EASE đổi do số chiều hay do thành phần rổ? | M7 | Nên có | Supplement |

## 2. Quy ước chung

**Ký hiệu**

- p: số tài sản; n: số ngày; k = ⌊n^0.35⌋: số điểm cực trị mỗi đuôi; u = 1 − k/n.
- α: chỉ số đuôi. Dùng `df` cho bậc tự do và `ν` cho số mũ ngưỡng, không dùng chung ký hiệu.
- λ = q(u)/p, với q là phân vị của cú sốc riêng.
- G(λ): đường cong giới hạn ở Định lý 1.
- D_ij = Ψ_ij − Ψ_ji.

**Bốn cách trừ nhân tố, dùng thống nhất trong mọi thí nghiệm**

| Tên | Nhân tố lấy từ đâu | Vai trò |
|---|---|---|
| Oracle | Nhân tố thật (chỉ có trong mô phỏng) | Mốc đúng |
| PCA nội sinh | Chính nhóm đang xét | Đối tượng nghiên cứu |
| LOO nội sinh | Các tài sản khác trong nhóm | Đối tượng nghiên cứu |
| PCA ngoại sinh | Tài sản **ngoài** nhóm | Đối chứng dùng được trên dữ liệu thật |

**Báo cáo và tái lập**

- Mọi ước lượng đi kèm sai số chuẩn Monte Carlo hoặc khoảng tin cậy.
- Mỗi thí nghiệm có một seed gốc; mỗi lần lặp có luồng ngẫu nhiên riêng sinh từ seed đó.
- Chốt tiêu chí ở mục 3 trước khi chạy. Thay đổi về sau phải ghi vào mục 8.

## 3. Các thí nghiệm

### E1. Chồng khít dữ liệu theo λ

**Giả thuyết.** Khi p tăng, Ψ chỉ phụ thuộc (u, p) qua λ và hội tụ về G(λ).

**Thiết lập**

- Mô hình: X_i = F + ε_i, cú sốc Student-t độc lập.
- df ∈ {2.5, 3, 4, 5}; p ∈ {5, 10, 20, 40, 80, 160}; λ ∈ {0.1, 0.25, 0.5, 1, 2, 4, 8}.
- Phương pháp: PCA quần thể **và** LOO quần thể. Bản hiện tại chỉ có PCA.
- Lấy mẫu quan trọng như bản hiện tại. Với LOO, hỗn hợp đề xuất phải có thêm thành phần cho cú nhảy của F, vì phần dư vẫn còn (1 − b_p)F.
- Tăng số mẫu cho đến khi sai số chuẩn ≤ 0.003 ở mọi điểm. Bản hiện tại có điểm lên tới 0.009 ở df=5.
- Tính cả sai số của CDF biên: chia mẫu tham chiếu thành 10 lô độc lập rồi lấy phương sai giữa các lô.

**Đo lường.** Sai lệch lớn nhất và trung bình của |Ψ − G| theo p.

**Tiêu chí.** Đạt nếu sai lệch lớn nhất ≤ 0.02 tại p ≥ 80 và giảm theo p, xét trong phạm vi sai số Monte Carlo.

**Sản phẩm.** Hình chính số 1: bên trái là Ψ theo u (các đường tách rời), bên phải là Ψ theo λ (các đường chồng khít), mỗi df một hàng.

### E2. Tải không đồng nhất và nhân tố ước lượng

**Giả thuyết.** Với tải b_i khác nhau, dự đoán được mở rộng theo từng cặp:

λ_ij = q(u) · (s_i / s_j) · b_i b_j / ‖b‖²

trong đó s_i là thang đo cú sốc của tài sản i. Đây là **suy luận heuristic** từ hệ số của phép chiếu I − bbᵀ/‖b‖², chưa phải định lý. Khi b_i = 1 và s_i bằng nhau, nó trở về λ = q(u)/p.

**Thiết lập**

| Yếu tố | Mức |
|---|---|
| Tải | Bằng nhau; U(0.5, 1.5) |
| Thang đo s_i | Bằng nhau; U(0.7, 1.3) |
| Vector tải dùng để chiếu | Biết trước; PCA ước lượng |
| p | 5, 10, 20, 60 |
| n | 1.201; 2.103; 20.000 |
| df | 3, 5 |

- 300 lần lặp mỗi cấu hình. Tổng cộng 192 cấu hình.
- Nếu cần cắt bớt: giữ n=2.103 cho toàn bộ lưới, chỉ chạy hai mức n còn lại ở df=3.

**Đo lường**

- Hồi quy Ψ_ij quan sát theo G(λ_ij) trên các cặp: hệ số góc, hệ số chặn, sai số trung bình.
- Phần sai lệch tăng thêm khi thay tải biết trước bằng tải ước lượng.

**Tiêu chí.** Đạt nếu hệ số góc nằm trong [0.9, 1.1] và sai số tuyệt đối trung bình ≤ 0.02 tại p ≥ 20. Ở p = 5 và 10, chỉ báo cáo độ lệch, vì G là giới hạn khi p lớn.

**Sản phẩm.** Hình chính số 2: Ψ_ij quan sát so với G(λ_ij), tách theo tải biết trước và tải ước lượng.

### E3. Mất hướng nhân quả

**Giả thuyết.** Khi có cạnh thật i→j, phép trừ nội sinh kéo D_ij về 0 khi λ tăng, còn oracle giữ nguyên D_ij.

**Mốc lý thuyết.** Với một cạnh 1→2 có hệ số β, sau khi trừ nhân tố thật:

- Ψ₁₂ = 1 và Ψ₂₁ = 1/2 + (1/2)·β^α/(1+β^α)
- D₁₂ = 1/[2(1+β^α)], ví dụ 0.470 khi β=0.4 và α=3.

Sau phép trừ nội sinh với ma trận nguồn không có phần tử 0, cả hai hệ số tiến về 1 nên D₁₂ → 0. Nên viết kết quả này thành hệ quả của Mệnh đề 1.

**Thiết lập**

- Hai cấu trúc: một cạnh duy nhất; DAG thưa ngẫu nhiên với bậc trung bình 1.
- β ∈ {0.3, 0.6}; df ∈ {3, 5}; p ∈ {5, 10, 20, 60}.
- Mức cực trị 1 − u ∈ {10⁻², 10⁻³, 10⁻⁴}, với n đủ lớn để có ít nhất 100 điểm vượt ngưỡng mỗi đuôi.
- Phương pháp: dữ liệu thô, Oracle, PCA nội sinh, LOO nội sinh, PCA ngoại sinh. Với PCA ngoại sinh, sinh thêm 60 tài sản chỉ chịu nhân tố chung.
- 200 lần lặp mỗi cấu hình.

**Đo lường**

- D_ij trung bình trên các cạnh thật.
- Tỷ lệ quan hệ tổ tiên bị EASE đảo ngược. Khi hòa điểm, chọn ngẫu nhiên, nên mốc "không còn thông tin" là 50%.
- Tỷ lệ cặp có cả Ψ_ij và Ψ_ji > 0.95. Tổ hợp (1,1) không ứng với cấu trúc nào trong Bảng 2 của Gnecco và cộng sự, nên có thể dùng làm cờ cảnh báo.

**Tiêu chí.** Đạt nếu D_ij nội sinh giảm theo λ trong khi oracle và ngoại sinh giữ trong ±0.05 so với mốc của chúng ở λ nhỏ nhất.

**Lưu ý.** Hình 4 hiện tại cho thấy PCA/LOO chỉ đảo khoảng 1% ở p=20. Điều đó phù hợp với λ nhỏ, và nên được trình bày đúng như vậy: trừ nhân tố có lợi khi λ nhỏ, có hại khi λ lớn.

**Sản phẩm.** Hình chính số 3: D_ij và tỷ lệ đảo theo λ, bốn cách trừ nhân tố.

### E4. Nhân tố nội sinh so với ngoại sinh trên cổ phiếu thật

Đây là thí nghiệm nối lý thuyết với dữ liệu, nên làm trước tiên.

**Ý tưởng.** Lấy một nhóm con S gồm p cổ phiếu từ 60 mã. Trừ nhân tố thị trường theo hai cách trên **cùng nhóm, cùng ngày**:

- Nội sinh: PCA trên chính S. Cú sốc riêng của S bị trộn vào nhau.
- Ngoại sinh: PCA trên 60 − p mã còn lại. Cú sốc riêng của S không bị trộn.

Đại lượng chính là Δ(p) = Ψ̄_nội sinh − Ψ̄_ngoại sinh. Phụ thuộc có thật giữa các cổ phiếu xuất hiện ở cả hai vế nên phần lớn bị triệt tiêu.

**Giả thuyết.** Δ(p) dương, giảm theo p và bám theo G(λ) − 1/2.

**Kỳ vọng từ thử nghiệm sơ bộ** (n=2.103, k=14, dữ liệu mô phỏng, chi tiết ở Phụ lục A):

| p | λ (df=3) | Δ mô phỏng (df=3) | Δ mô phỏng (df=5) |
|---|---|---|---|
| 3 | 1.76 | 0.404 | 0.322 |
| 5 | 1.05 | 0.224 | 0.129 |
| 10 | 0.53 | 0.074 | 0.032 |
| 20 | 0.26 | 0.020 | 0.008 |
| 30 | 0.18 | 0.009 | 0.003 |

Khi thêm biến động chung (độ lệch chuẩn log 0.2), cả hai mức Ψ đều tăng, nhưng Δ thay đổi không quá 0.031 ở p=3 và không quá 0.015 từ p=5 trở lên. Vì vậy Δ ít nhạy với điểm phản biện M5 hơn hẳn so với mức Ψ.

**Thiết lập trên dữ liệu thật**

- p ∈ {3, 5, 10, 20, 30}, 500 nhóm con ngẫu nhiên cho mỗi p.
- Với p ≤ 10, mỗi ngành tối đa một mã. Panel có 10 nhóm ngành, trong đó HAG và FPT đứng riêng. Với p lớn hơn, phân bổ theo tỷ lệ ngành.
- Lặp lại với LOO nội sinh và trung bình của các mã ngoài nhóm.
- Dùng phần dư GARCH như phân tích chính; kiểm tra lại với lợi suất.
- Khoảng tin cậy: bootstrap khối 20 ngày trên toàn panel, 999 lần, giữ nguyên các nhóm con. Không dùng độ lệch chuẩn giữa các nhóm con làm sai số chuẩn, vì các nhóm chồng lấn nhau.
- Đường dự đoán: ước lượng q(u) từ phần dư ngoại sinh, tính λ_ij như E2, rồi lấy trung bình G(λ_ij) − 1/2. Với p nhỏ, thêm đường mô phỏng hữu hạn p, vì G đánh giá thấp hiệu ứng (0.330 so với 0.404 ở p=3).

**Tiêu chí**

- Đạt: khoảng tin cậy 95% của Δ nằm trên 0 tại p = 3, 5, 10 và Δ giảm theo p.
- Khớp định lượng: đường mô phỏng hữu hạn p nằm trong khoảng tin cậy tại ít nhất 4 trên 5 mức p.
- Không đạt: vẫn báo cáo, và giới hạn kết luận của bài ở mô hình cú sốc độc lập.

**Rủi ro.** Nhân tố ngoại sinh có thể kém khớp hơn, để lại nhân tố thị trường trong phần dư và làm Ψ ngoại sinh tăng. Khi đó Δ bị kéo **xuống**, tức kiểm định thiên về thận trọng. Báo cáo kèm R² và Ψ giữa thị trường với phần dư của cả hai cách.

**Sản phẩm.** Hình chính số 4: Δ(p) trên dữ liệu thật, đường dự đoán G và đường mô phỏng hữu hạn p.

### E5. Đối chứng biến động chung

**Giả thuyết cần loại trừ.** Mức Ψ̄ ≈ 0.545 của phần dư LOO chỉ do biến động chung, không do mạng lưới.

**Phần mô phỏng**

- Cú sốc t(5) độc lập nhân với σ_t = exp(s·g_t), g_t chuẩn tắc; s ∈ {0, 0.1, 0.2, 0.3, 0.4}.
- Hai dạng g_t: độc lập theo ngày; AR(1) hệ số 0.95.
- n=2.103, p=60, 200 lần lặp. Mốc sơ bộ: Ψ̄ = 0.501, 0.542, 0.586 tại s = 0, 0.2, 0.3.

**Phần dữ liệu thật**

1. Ước lượng σ_t từ độ phân tán chéo của phần dư. Với cặp (i, j), loại cả i và j khi tính để không tạo ra hiệu ứng nội sinh mới.
2. Chia phần dư cho σ̂_t rồi tính lại Ψ̄, số cặp cùng ngành và D_ij.
3. Sinh dữ liệu giả không có mạng lưới, dùng σ̂_t ước lượng được, rồi so Ψ̄ của nó với dữ liệu thật.

**Diễn giải.** Nếu Ψ̄ giảm về gần 0.50 sau bước 2, phải viết rõ rằng mức phụ thuộc chung chủ yếu do biến động. Chỉ phần còn lại mới được gọi là cấu trúc mạng.

### E6. Suy luận về hướng có đủ lực

**Vấn đề hiện tại.** Nếu p-value có dạng (1+b)/(B+1), với 1.770 cặp và B=4.999 thì p hiệu chỉnh Holm nhỏ nhất là 0.354. Kết luận "Holm không bác bỏ cặp nào" khi đó là tất yếu.

**Thay đổi**

- Dùng max-T làm phép kiểm **chính**, vì nó không bị chặn bởi mức sàn này ở B=4.999.
- Holm chỉ giữ nếu B ≥ 35.399 (từ điều kiện 1770/(B+1) ≤ 0.05). Nếu không, bỏ khỏi bài.
- BH chỉ giữ khi báo cáo kèm số cặp chạm mức sàn.
- Với tail-Granger (3.540 cặp có hướng), áp dụng cùng nguyên tắc: Holm 5% cần B ≥ 70.799.

**Mô phỏng hiệu chuẩn tại p=60**

- Không có cạnh: đo tỷ lệ sai toàn họ. 500 lần lặp cho sai số chuẩn khoảng 1 điểm phần trăm quanh mức 5%.
- Có 10 cạnh thật, β ∈ {0.3, 0.5, 0.8}: đo lực kiểm định.
- Phương pháp: Oracle và LOO nội sinh, có và không có biến động chung s=0.2.
- Bootstrap khối 20 ngày, B=999 trong mô phỏng.

**Tiêu chí diễn giải**

- Lực ≥ 80%: được viết "không tìm thấy bằng chứng cho cạnh cỡ β trở lên".
- Lực < 80%: chỉ được viết "phép kiểm không đủ lực để kết luận". Khoảng max-T hiện rộng khoảng ±0.3 đến ±0.37, trong khi |D| giới hạn tối đa là 0.5, nên trường hợp này dễ xảy ra.

**Chi phí.** Một ma trận Ψ ở p=60 mất khoảng 0.016 giây trên máy này. Mỗi cấu hình 500 × 999 cần khoảng 2.2 giờ trên một nhân, chưa kể bước khớp lại nhân tố.

### E7. Cấu trúc ngành so với đối chứng đơn giản

**Câu hỏi.** Hệ số đuôi có cho biết điều gì mà tương quan phần dư thông thường không cho?

**Thiết lập**

- Định nghĩa rõ độ mạnh của cặp, đề xuất: S_ij = (Ψ_ij + Ψ_ji)/2. Cần đối chiếu với định nghĩa đã dùng để tạo các file `sector_pairs_*.csv`.
- So sánh: Ψ; tương quan Pearson; tương quan Spearman. Mỗi loại tính trên phần dư một nhân tố, phần dư có thêm nhân tố ngành, và phần dư đã chỉnh biến động (E5).
- Nhân tố ngành của mã i tính từ các mã khác cùng ngành. Bỏ qua ngành chỉ có một mã.
- Hai giai đoạn không chồng lấn: 2018–2023 và 2024–2026. Không coi toàn mẫu là lần xác nhận thứ ba.

**Đo lường**

- Số cặp cùng ngành trong 50 cặp mạnh nhất. Kỳ vọng chính xác là 50 × 235/1770 = 6.638, không cần mô phỏng.
- Mức lặp lại của **từng cặp** giữa hai giai đoạn. Hiện có 13/50 cặp chung, cả 13 đều cùng ngành (ngẫu nhiên: 1.4), và tương quan độ mạnh là 0.18.
- Khoảng tin cậy bootstrap khối cho chênh lệch giữa Ψ và Pearson.

**Diễn giải.** Nếu Pearson cho kết quả tương đương, trình bày cấu trúc ngành như bước kiểm tra tính hợp lý, không phải đóng góp.

### E8. Thứ tự EASE: số chiều hay thành phần rổ

**Vấn đề hiện tại.** Rổ 20, 60 và 100 mã khác nhau cả về số chiều lẫn thành phần, và các Spearman không có khoảng tin cậy.

**Thiết lập**

- Từ 100 mã, lấy 200 nhóm con cho mỗi p ∈ {20, 40, 60, 80}, phân tầng theo ngũ phân vị của tải để giữ phân phối tải gần như nhau.
- Tải ước lượng trên nửa đầu mẫu, thứ tự EASE tính trên nửa sau, để hai đại lượng không dùng chung nhiễu.
- Phương pháp: dữ liệu thô, PCA nội sinh, LOO nội sinh.
- Bootstrap khối 20 ngày, 999 lần.

**Đo lường.** Spearman giữa vị trí EASE và tải, kèm khoảng tin cậy 95%. Mốc tham chiếu: sai số chuẩn khi không có liên hệ khoảng 1/√(p−1), tức 0.23 ở p=20.

**Bổ sung cho Mệnh đề 3.** Báo cáo khoảng cách chọn Δ so với sai số ước lượng. Ở p=60, Δ ≤ 1/116 ≈ 0.0086, còn sai số mỗi hệ số khoảng 0.055. Vì vậy chỉ nên khẳng định xu hướng thứ tự, không khẳng định thứ tự chính xác.

## 4. Giao thức dữ liệu

1. **Đóng băng dữ liệu** đến 25/11/2026, lưu mã băm của từng file.
2. **Thiên lệch sống sót.** Yêu cầu đủ lịch sử giá đã loại các mã hủy niêm yết. Ghi số mã bị loại và lý do. Nếu có dữ liệu, chạy lại E4 với panel không yêu cầu đủ lịch sử.
3. **Biên độ giá.** Ghi sàn giao dịch theo từng ngày cho từng mã, vì biên độ khác nhau giữa các sàn. Báo cáo tỷ lệ điểm cực trị nằm sát biên, và chạy lại E4 sau khi bỏ những ngày đó.
4. **Mã có biến động bất thường.** Chạy lại E4 khi bỏ PNJ và DGC.
5. **Độ nhạy ngưỡng.** ν ∈ {0.30, 0.35, 0.40} cho E4 và E7. Mức 0.35 là phân tích chính.
6. **Khám phá và xác nhận.** Dữ liệu đến 25/11/2026 đã được xem trong quá trình phát triển, nên mọi kết quả trên đó là khám phá, trừ khi tiêu chí đã chốt trước khi tính. Dữ liệu sau ngày này có thể làm tập xác nhận khi đủ dài.

## 5. Thứ tự thực hiện

| Bước | Việc | Điều kiện để đi tiếp |
|---|---|---|
| 1 | Chốt mục 2, 3 và định nghĩa S_ij; đóng băng dữ liệu | Hai tác giả đồng ý |
| 2 | E4 | Quyết định trục của bài, xem bảng dưới |
| 3 | E1 và E2 | Đường dự đoán dùng được cho E4 |
| 4 | E3 | Có hệ quả của Mệnh đề 1 kèm chứng minh |
| 5 | E5 và E6 | Quyết định câu chữ về mạng lưới và về hướng |
| 6 | E7 và E8 | Đưa vào supplement |

**Quyết định sau E4**

| Kết quả E4 | Hướng viết bài |
|---|---|
| Δ > 0 và khớp dự đoán | λ là công cụ chẩn đoán đã được kiểm chứng trên dữ liệu thật |
| Δ > 0 nhưng lệch dự đoán | Hiệu ứng có thật; độ lớn cần mô hình phụ thuộc phong phú hơn, dùng E2 và E5 để giải thích |
| Δ ≈ 0 | Bài lý thuyết và mô phỏng; phần thực nghiệm chỉ minh họa giới hạn áp dụng |

## 6. Xử lý các phân tích hiện có

| Phân tích | Đề xuất | Lý do |
|---|---|---|
| Hình 1, mô phỏng chiếu | Gộp vào E1 | Trùng nội dung |
| Hình 2, vùng chuyển tiếp | Thay bằng E1 | Thiếu LOO, ít mức p |
| So sánh autoencoder | Supplement | Không kiểm định định lý nào |
| Mô phỏng tổ tiên, Hình 4 | Thay bằng E3 | Chưa quét theo λ |
| Bất đối xứng theo cặp | Giữ, sửa theo E6 | Cần đủ lực và đủ B |
| Tail-Granger | Supplement | Câu hỏi về độ trễ, khác trục chính |
| Dự báo bằng đuôi nguồn | Supplement hoặc bỏ | Không liên quan λ |
| CoVaR, Diebold–Yilmaz, TENET, GPD | Bỏ hoặc supplement | Khác đơn vị, khác câu hỏi |
| Rổ lồng nhau 20/60/100 | Thay bằng E8 | Lẫn số chiều với thành phần |

## 7. Rủi ro chính

| Rủi ro | Cách xử lý |
|---|---|
| Công thức λ_ij ở E2 không khớp | Chỉ giữ λ cho tải bằng nhau; dùng mô phỏng hữu hạn p cho E4 |
| Đuôi của phần dư thật nhẹ hơn t(5) | Hiệu ứng nhỏ hơn bảng ở E4; dựa vào p = 3 và 5 |
| Ước lượng q(u) nhiễu do chỉ có 14 điểm mỗi đuôi | Gộp phần dư chuẩn hóa giữa các mã; báo cáo dải λ thay vì một số |
| Chạy E6 quá lâu | Chạy song song theo lần lặp; giảm số mức β trước khi giảm số lần lặp |

## 8. Nhật ký thay đổi thiết kế

| Ngày | Thay đổi | Lý do | Đã xem kết quả liên quan chưa? |
|---|---|---|---|
| 23/12/2026 | Bản đầu tiên | Sau vòng phản biện nội bộ | Đã xem kết quả của bản thảo hiện tại và thử nghiệm ở Phụ lục A |
| 23/12/2026 | E1: u = H(λp) theo đúng định nghĩa λ = q(u)/p; ngưỡng của R₁ tìm bằng mẫu dẫn. Sai số chuẩn lấy từ 10 lượt chạy độc lập hoàn toàn (ngưỡng, CDF biên, mẫu chính) | Bao gồm mọi nguồn sai số, không chỉ CDF biên | Chưa, chốt trước khi chạy |
| 23/12/2026 | E2: tải và thang đo rút một lần cho mỗi p, giữ cố định qua 300 lần lặp; Ψ_ij lấy trung bình trên các lần lặp rồi mới hồi quy. Khi tải và thang đo đều bằng nhau thì λ_ij là hằng số, nên chỉ báo cáo độ lệch | Hệ số góc không xác định khi biến giải thích là hằng số | Chưa, chốt trước khi chạy |
| 23/12/2026 | E3: CDF biên ước lượng từ 20.000 dòng đầu, điểm cực trị lấy từ toàn mẫu, k = 100 | Giảm chi phí ở n = 10⁶ | Chưa, chốt trước khi chạy |
| 23/12/2026 | E4: đường mô phỏng chính dùng cú sốc Student-t độc lập, tải, thang đo và df hiệu chỉnh từ panel; đường phụ hoán vị độc lập phần dư ngoại sinh thực nghiệm. Chỉ đường chính dùng để xét tiêu chí | Chốt trước đường dùng để đánh giá | Chưa, chốt trước khi chạy |
| 23/12/2026 | E4: khoảng tin cậy chính là bootstrap phân vị; báo cáo thêm khoảng bootstrap cơ bản | Bootstrap lặp ngày nên có thể lệch | Chưa, chốt trước khi chạy |
| 23/12/2026 | E5: σ̂_t là trung bình |phần dư| chéo, loại i và j; chạy cùng phép chỉnh trên dữ liệu mô phỏng s = 0 và 0.2 làm mốc | σ̂_t có nhiễu ước lượng, tự nó tạo phụ thuộc chung | Chưa, chốt trước khi chạy |
| 23/12/2026 | E6: max-T chuẩn hóa theo sai số bootstrap từng cặp; mô phỏng dùng t(5), tải 0.8, 10 cạnh rời nhau; 500 lần lặp cho cấu hình không cạnh, 200 cho cấu hình có cạnh. Dữ liệu thật dùng B = 39.999 nên giữ được Holm | Mức sàn 1770/(B+1) = 0.044 | Chưa, chốt trước khi chạy |
| 23/12/2026 | E7: S_ij = (Ψ_ij + Ψ_ji)/2; Pearson và Spearman dùng trị tuyệt đối, bản có dấu báo cáo kèm | Ψ hai đuôi không phân biệt dấu | Chưa, chốt trước khi chạy |
| 23/12/2026 | Tail-Granger, CoVaR, Diebold–Yilmaz, TENET, autoencoder: không chạy lại | Mục 6 đã chuyển ra ngoài trục chính | Chưa, chốt trước khi chạy |
| 23/12/2026 | E4 thêm biến thể bỏ DGC và POW; E8 thêm biến thể bỏ HNG; đường G cho LOO dùng hệ số hồi quy riêng thay vì vector PCA | Rà soát code: DGC, POW có phiên sau tạm ngừng hoặc vượt biên độ 7%; HNG có 13 phiên vượt; LOO lan truyền cú sốc theo hệ số khác PCA | Mới xem bản chạy thử cỡ nhỏ, chưa xem kết quả đầy đủ |
| 23/12/2026 | Đổi số theo bản thảo: Định lý 1 cũ thành Mệnh đề 1, Định lý 2 cũ thành Định lý 1, Mệnh đề 2 cũ thành Mệnh đề 3 | Định lý 1 cũ là mở rộng trực tiếp của Lemma 2 trong Gnecco và cộng sự (2021) | Không ảnh hưởng thí nghiệm |

## Phụ lục A. Thử nghiệm sơ bộ cho E4 và E5

**E4.** Dữ liệu mô phỏng, không phải dữ liệu thị trường.

- X = σ_t(0.8F + ε), 60 tài sản, cú sốc Student-t, n=2.103, k=14.
- 24 panel, mỗi panel 12 nhóm con cho mỗi p. PCA ước lượng trên dữ liệu chuẩn hóa.
- Độ lệch chuẩn của Δ giữa các panel lớn nhất là 0.010, nhỏ hơn hiệu ứng ở mọi mức p trong bảng của E4.
- Tải và thang đo bằng nhau, không có cấu trúc ngành. Dữ liệu thật sẽ nhiễu hơn.

**E5.** 25 panel cho mỗi mức s, p=60, trừ trung bình chéo thay cho PCA ước lượng. Chỉ thử dạng g_t độc lập theo ngày.

Hai thử nghiệm này chỉ để chọn cỡ mẫu và kiểm tra tính khả thi. Không trích các số trên vào bài; hãy chạy lại theo thiết kế đầy đủ.
