# Siêu tham số trong bản thảo và mã nguồn

Cập nhật 23/12/2026. Nguồn: `manuscript/main.tex`, `manuscript/supplement.tex`, `manuscript/reproducibility/finite_size.py`, `FEASE/src`, `FEASE/thiet_ke_thuc_nghiem.md`.

**Cột "Căn cứ"**

- **[G]** Có trong tài liệu gốc được trích dẫn.
- **[T]** Có lý do ghi trong bản thảo hoặc bản thiết kế.
- **[Q]** Quy ước thông dụng hoặc suy ra từ công thức. Lý do do người viết bảng này nêu, chưa ghi trong bài.
- **[?]** Không tìm thấy lý do được ghi lại. Cần tác giả bổ sung hoặc kiểm tra độ nhạy.

Ký hiệu: n là số ngày, p là số tài sản, df là bậc tự do Student-t, B là số lần bootstrap.

## 1. Tham số dùng chung

| Tham số | Giá trị | Ý nghĩa | Vì sao chọn | Căn cứ |
|---|---|---|---|---|
| Số mũ ngưỡng ν | 0,35; độ nhạy 0,30 và 0,40 | Số ngày cực trị mỗi đuôi k = ⌊n^ν⌋. ν lớn: ước lượng ít nhiễu nhưng lẫn ngày bình thường | Gnecco và cộng sự dùng n^0,4 trong mô phỏng và dữ liệu sông, k = 10 (khoảng n^0,3) với dữ liệu tài chính. 0,35 nằm giữa, và hai mức kia được chạy làm độ nhạy. Việc chọn đúng 0,35 thì không có lý do được ghi | [G] cho khoảng 0,3–0,4; [?] cho 0,35 |
| k tương ứng (ν = 0,35) | n = 2.103: 14; 2.101: 14; 1.383: 12; 1.201: 11; 720: 10; 601: 9 | Số điểm cực trị mỗi đuôi | Suy ra từ ν | [Q] |
| Độ dài khối bootstrap | 20 ngày; độ nhạy 10 và 40 trong bản thảo | Giữ phụ thuộc theo thời gian khi lấy mẫu lại | Khoảng một tháng giao dịch. Mức n^(1/3) ≈ 13 cũng cùng cỡ. Mã mới chưa chạy lại 10 và 40 | [?] |
| Mức tin cậy | 95% (mức ý nghĩa 5%) | Khoảng tin cậy, kiểm định | Quy ước | [Q] |
| Khoảng tin cậy chính | Bootstrap phân vị; kèm khoảng cơ bản | Cách đổi mẫu bootstrap thành khoảng | Bootstrap lặp ngày nên có thể lệch, vì vậy báo cáo cả hai | [T] |
| B thông thường | 999 | Số lần bootstrap (E4, E5, E7, E8) | Đủ cho phân vị 2,5% và 97,5%; dạng 999 cho p-value tròn | [T] về giá trị, [Q] về lý do |
| B cho độ nhạy | 299 | E4 (biến thể), E8 (bỏ HNG) | Giảm thời gian chạy; chỉ dùng xem chiều hướng | [Q] |
| Hạt giống | 20261201 đến 20261208 | Mỗi thí nghiệm một hạt giống | Tái lập được. Bản thảo cũ dùng 20261129 | [Q] |

## 2. Dữ liệu và GARCH

| Tham số | Giá trị | Ý nghĩa | Vì sao chọn | Căn cứ |
|---|---|---|---|---|
| Ngày đóng băng | 25/11/2026 | Không dùng dữ liệu sau ngày này | Cố định dữ liệu, kèm mã băm | [T] |
| Đầu mẫu chính | 01/06/2018, sau khi ghép còn từ 05/06/2018 | Cửa sổ 60 mã | Không ghi lý do | [?] |
| Đầu mẫu mở rộng | 04/01/2022 | Cửa sổ 100 mã | Không ghi lý do; mã thêm vào cần đủ lịch sử | [?] |
| Panel chính | 60 mã, 2.103 ngày | Chỉ giữ ngày đủ mọi mã (bỏ 17 ngày) | PCA và bootstrap cần panel đầy đủ | [T] về quy tắc, [?] về con số 60 |
| Số mã thêm | 40 | Đưa panel lên 100 mã | Tạo rổ 100 mã; không phải VN100 chính thức | [T] |
| Tỷ lệ ngày có dữ liệu | ≥ 99% | Lọc mã thêm | Tránh mất ngày khi ghép | [Q] |
| Xếp hạng thanh khoản | Trung vị giá trị giao dịch 2022–2023 | Chọn 40 mã | Tiêu chí thanh khoản. Giai đoạn chọn trùng với mẫu so sánh, bài đã nêu | [T] |
| Mô hình biến động | GARCH(1,1), trung bình hằng số, sai số Student-t | Lọc biến động theo thời gian | Khung Bollerslev; (1,1) là lựa chọn chuẩn, Student-t hợp với đuôi dày | [G]/[Q] |
| Hệ số nhân lợi suất | 100 | Đổi sang phần trăm | Giúp tối ưu số ổn định | [Q] |
| Ngưỡng "sát biên độ" | ±6,5% và giá đóng cửa bằng giá cao nhất hoặc thấp nhất | Đánh dấu ngày chạm biên độ | Biên độ HOSE là 7%, trừ hao bước giá | [Q] |
| Mã loại khi kiểm tra độ nhạy | {PNJ, DGC}, {DGC, POW}, HNG | Bỏ mã có biến động bất thường | DGC, POW có phiên sau tạm ngừng hoặc vượt 7%; HNG có 13 phiên vượt | [T] |

## 3. Suy luận trong bản thảo

| Tham số | Giá trị | Ý nghĩa | Vì sao chọn | Căn cứ |
|---|---|---|---|---|
| B chính | 4.999 | Kiểm định bất đối xứng 1.770 cặp | Không ghi lý do. **Quá nhỏ cho Holm**: p nhỏ nhất sau hiệu chỉnh là 0,354 | [?] |
| B cho khối 10 và 40 | 999 | Độ nhạy | Giảm thời gian | [Q] |
| Hiệu chỉnh đa kiểm định | BH 5%, Holm 5%, max-T 5% | Kiểm soát sai lầm khi thử nhiều cặp | Các đích kiểm soát của Benjamini–Hochberg và Holm | [G] |
| Hiệu chuẩn 10 biến | 100 lần lặp, hệ số 0,4 | Kiểm tra mức sai và lực | Không ghi lý do | [?] |
| Số cặp mạnh nhất | 12, 50, 100 | Đo tập trung ngành | Ba mức để không phụ thuộc một ngưỡng; các con số không có lý do ghi lại | [?] |
| Số hoán vị nhãn ngành | 9.999 | p-value cho tập trung ngành | p nhỏ nhất 0,0001; sau Holm 9 phép thử là 0,0009 | [Q] |
| Ba giai đoạn | Toàn mẫu, 2018–2023, 2024–2026 | Kiểm tra lặp lại | Không ghi lý do cắt ở cuối 2023 | [?] |
| Độ trễ thị trường | 0, 1, 2 ngày | Loại ảnh hưởng trễ của thị trường | Không ghi lý do | [?] |

## 4. Mô phỏng trong bản thảo (sẽ thay bằng E1–E3)

| Tham số | Giá trị | Ý nghĩa | Vì sao chọn | Căn cứ |
|---|---|---|---|---|
| Hình 1 | df = 3; p = 3, 10, 30; n = 2.103, 20.000, 200.000; 100, 50, 20 lần lặp | Hội tụ về giới hạn | n đầu bằng dữ liệu thật; ít lần lặp hơn khi n lớn để giảm chi phí | [Q] |
| Vùng chuyển tiếp | df = 3, 5; p = 5, 20, 80; λ = 0,1 đến 4 | So với đường G | Phủ hai phía của λ = 1 | [Q] |
| Mẫu quan trọng, mẫu biên, mẫu đường giới hạn | 40.000; 200.000; 500.000 | Độ chính xác Monte Carlo | Không ghi lý do; cỡ mẫu hiệu dụng nhỏ nhất 1.029 | [?] |
| Trọng số hỗn hợp | 0,85 cho cú sốc của chính nó; 0,15 chia cho các cú sốc khác | Lấy mẫu sự kiện hiếm | Sự kiện cực trị chủ yếu do cú sốc của chính nó, nên dồn mẫu vào đó. Không làm lệch ước lượng, chỉ ảnh hưởng phương sai | [Q] |
| Mô phỏng tổ tiên | 20 biến, n = 2.400 (1.200 + 1.200), hệ số 0,4, phi tuyến −0,8; 0; +0,8; 30 lần lặp | EASE có giữ thứ tự không | Không ghi lý do | [?] |

## 5. Phụ lục: phương pháp so sánh

| Nhóm | Tham số và giá trị | Ý nghĩa | Vì sao chọn | Căn cứ |
|---|---|---|---|---|
| Chia thời gian | 6 đoạn; bắt đầu sau 750 quan sát; huấn luyện tối đa 1.000 ngày; đánh giá tối đa 252 ngày | Chỉ học từ quá khứ | 252 ngày là khoảng một năm giao dịch, 750 là khoảng ba năm | [Q] |
| Số nhân tố K | 1 và 2 | Độ phức tạp của PCA và autoencoder | So ở cùng số nhân tố | [T] |
| Autoencoder | 8 nút ReLU; Adam, tốc độ học 0,005; lô 256; phạt L1 0,0001; tối đa 250 vòng; dừng sớm 25; 3 hạt giống; 15% kiểm định; che 20% tọa độ | Huấn luyện mạng | Không ghi quá trình dò tham số | [?] |
| Tail-Granger | Độ trễ 1, 3, 5; hạng mục tiêu ≤ 0,8; hạng thị trường ≤ 0,9; điểm dưới 0,5 đặt về 0; phân vị 99%; B = 1.999 | Phản ứng trễ ở đuôi | Hai mức hạng nhằm loại ngày mục tiêu hoặc thị trường đã cực trị. B = 1.999 quá nhỏ cho Holm trên 3.540 cặp | [Q]; giá trị cụ thể [?] |
| Hiệu chuẩn Tail-Granger | 200 lần lặp; 6 mã; 1.000 ngày; 199 lần lấy mẫu lại; hệ số 0,5 | Mức sai và lực | Cỡ nhỏ để giảm chi phí; bài đã nêu giới hạn | [?] |
| Biến thanh khoản | Trung bình 20 ngày (Amihud, tỷ lệ ngày lợi suất 0) | Kiểm soát thanh khoản | Khoảng một tháng giao dịch | [Q] |
| Dự báo | 10 cặp điểm cao nhất; sự kiện mất mát 5%; B = 4.999, khối 20 | Đuôi nguồn có giúp dự báo không | Không ghi lý do cho số 10 | [?] |
| Delta CoVaR | Phân vị 5% | Rủi ro có điều kiện | Mức quen dùng | [Q] |
| Diebold–Yilmaz | VAR(1), ridge 0,1; tầm 5, 10, 20 | Mức liên thông | Tầm 10 là mức thường dùng; ridge 0,1 không có lý do ghi lại | [Q]/[?] |
| GPD kiểu Pasche | Ngưỡng 90% | Bắt đầu phần đuôi | Không ghi lý do | [?] |
| Ngẫu nhiên hóa hạng bằng nhau | 500 hạt giống | Ảnh hưởng của giá trị trùng | Đủ để lấy trung bình ổn định | [Q] |

## 6. Thí nghiệm mới (FEASE)

### E1. Chồng khít theo λ

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| df | 2,5; 3; 4; 5 | Từ đuôi rất dày đến nhẹ hơn; df > 2 để PCA có phương sai hữu hạn. df khớp từ dữ liệu là 4,47, nằm trong dải | [Q] |
| p | 5, 10, 20, 40, 80, 160 | Nhân đôi mỗi bước để thấy hội tụ | [Q] |
| λ | 0,1; 0,25; 0,5; 1; 2; 4; 8 | Phủ cả vùng gần độc lập lẫn gần bão hòa | [Q] |
| Sai số chuẩn mục tiêu | 0,003 | Bản cũ có điểm tới 0,009 ở df = 5 | [T] |
| Số lô | 10 mỗi vòng, tối đa 40; mỗi lượt 20.000 mẫu; mẫu biên 100.000 | Đo cả sai số của ngưỡng và phân phối biên; dừng khi đủ chính xác | [T] về 10 lô, [Q] phần còn lại |
| Trọng số hỗn hợp | 0,85 / 0,15 | Giữ như bản cũ | [Q] |
| Tìm ngưỡng | Bắt đầu 0,5·q, giảm hệ số 0,7, tối đa 30 lần | Chi tiết số | [Q] |
| Tiêu chí đạt | Sai lệch ≤ 0,02 tại p ≥ 80, giảm theo p (dung sai 2 sai số chuẩn) | Chốt trước khi chạy; mức 0,02 là chủ quan | [T] |
| Đường giới hạn G | 600 nút Gauss–Legendre; 500 điểm nội suy từ 10⁻⁴ đến 10⁴ | Sai số số học nhỏ hơn nhiều so với Monte Carlo | [Q] |

### E2. Tải không đồng nhất

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| Tải | Bằng 1, hoặc U(0,5; 1,5) | Trung bình 1 để so được với trường hợp đều | [Q] |
| Thang đo cú sốc | Bằng 1, hoặc U(0,7; 1,3) | Như trên | [Q] |
| p; n; df | 5, 10, 20, 60; 1.201, 2.103, 20.000; 3, 5 | 60, 1.201 và 2.103 khớp dữ liệu thật; 20.000 xem khi n lớn | [Q] |
| Số lần lặp | 300 | Cân bằng độ chính xác và 192 cấu hình | [Q] |
| Tiêu chí đạt | Hệ số góc trong [0,9; 1,1], sai số trung bình ≤ 0,02 tại p ≥ 20 | Chốt trước; các mức là chủ quan | [T] |

### E3. Mất hướng nhân quả

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| Cấu trúc | Một cạnh; DAG thưa bậc trung bình 1 | Trường hợp có công thức, và trường hợp gần mạng thưa | [T]/[Q] |
| Độ mạnh cạnh β | 0,3; 0,6 | Yếu và vừa | [Q] |
| Mức cực trị 1 − u | 10⁻², 10⁻³, 10⁻⁴ | Quét λ mà không đổi mô hình | [T] |
| Số điểm vượt ngưỡng | 100 mỗi đuôi, n = 100/(1 − u) | Giữ nhiễu như nhau giữa các mức | [T] |
| Mẫu ước lượng phân phối biên | 20.000 dòng | Giảm chi phí khi n = 10⁶ | [T] |
| Tài sản ngoài nhóm | 60 | Bằng cỡ panel thật | [Q] |
| Số lần lặp | 200 | Cân bằng chi phí | [Q] |
| Cờ cảnh báo | Ψ_ij và Ψ_ji đều > 0,95 | Dấu hiệu (1, 1) không ứng với cấu trúc nào của Gnecco; 0,95 là mức gần 1 chủ quan | [T]/[?] |
| Tiêu chí ổn định | Lệch ≤ 0,05 | Chốt trước; chủ quan | [T] |

### E4. Nhân tố nội sinh và ngoại sinh trên cổ phiếu

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| p | 3, 5, 10, 20, 30 | p nhỏ thì hiệu ứng lớn; dừng ở 30 để còn ít nhất 30 mã ước lượng nhân tố ngoại sinh | [T]/[Q] |
| Số nhóm con | 500 mỗi p; 100 cho mô phỏng và biến thể bỏ ngày chạm biên | Kết quả không phụ thuộc một nhóm; giảm chi phí ở phần phụ | [T]/[Q] |
| Quy tắc ngành | p ≤ 10: mỗi ngành tối đa một mã; lớn hơn: theo tỷ lệ ngành | Giảm phụ thuộc cùng ngành; panel chỉ có 10 nhóm ngành | [T] |
| Panel mô phỏng | 200 | Sai số chuẩn khoảng 0,0004–0,0013 | [Q] |
| df cú sốc; df nhân tố | 4,47; 3,74 (ước lượng) | Hợp lý cực đại trên phần dư ngoại sinh, không chọn tay | [T] |
| Dải q(u) | Phân vị 10%–90% giữa các mã | Chỉ có 14 điểm mỗi đuôi nên báo cáo dải | [T] |
| Tiêu chí hiện tượng | Khoảng tin cậy > 0 tại p = 3, 5, 10 và Δ giảm theo p | Chốt trước | [T] |
| Tiêu chí định lượng | Mô phỏng nằm trong khoảng tại ≥ 4/5 mức p | Chốt trước; mức 4/5 là chủ quan | [T] |

### E5. Biến động chung

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| Độ mạnh biến động s | 0; 0,1; 0,2; 0,3; 0,4 | Thử sơ bộ cho thấy s = 0,2 cho Ψ̄ ≈ 0,542, gần mức thật 0,545 | [T] |
| Tương quan ngày | 0 hoặc AR(1) hệ số 0,95; bỏ 500 bước đầu | Kiểm tra tính bền của biến động; 0,95 là mức bền cao | [T]/[Q] |
| df; tải | 5; 0,8 | Gần df khớp được (4,47); tải 0,8 không có lý do ghi lại | [Q]/[?] |
| Số lần lặp | 200 | Cân bằng chi phí | [Q] |
| Chặn df | [2,1; 30] | Giữ phương sai hữu hạn, tránh nghiệm vô nghĩa | [Q] |

### E6. Lực kiểm định hướng

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| B dữ liệu thật | 40.000 (40 phần × 1.000) | Holm cần B ≥ 35.399 | [T] |
| B mô phỏng | 999 | Đủ cho phân vị 95% của max-T | [T] |
| Số lần lặp | 500 khi không có cạnh; 200 khi có | 500 cho sai số khoảng 1 điểm phần trăm quanh 5% | [T] |
| β; s | 0; 0,3; 0,5; 0,8; và s = 0; 0,2 | Tìm cỡ cạnh phát hiện được; s = 0,2 lấy từ E5 | [T] |
| Số cạnh thật | 10 cạnh rời nhau | Mạng thưa, không có đường gián tiếp | [T]/[Q] |
| Mức lực đủ | 80% | Quy ước | [T] |

### E7. Cấu trúc ngành

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| Số cặp mạnh nhất | 50 | Giữ như bản thảo; ngẫu nhiên kỳ vọng 6,638 | [T] |
| Độ mạnh cặp | (Ψ_ij + Ψ_ji)/2 | Đại lượng đối xứng; khớp file kết quả cũ | [T] |
| Mốc so sánh | Pearson và Spearman, trị tuyệt đối | Ψ hai phía không phân biệt dấu | [T] |
| Giai đoạn | 2018–2023, 2024–2026 | Hai mẫu không chồng lấn | [T], mốc cắt [?] |

### E8. Số chiều và thứ tự EASE

| Tham số | Giá trị | Vì sao chọn | Căn cứ |
|---|---|---|---|
| p; số nhóm con | 20, 40, 60, 80; 200 nhóm | Lấy từ 100 mã nên p < 100 | [T] |
| Phân tầng | 5 nhóm theo tải | Giữ phân phối tải gần như nhau khi p đổi | [T] |
| Chia mẫu | Nửa đầu ước lượng tải, nửa sau tính thứ tự | Hai đại lượng không dùng chung nhiễu | [T] |

## 7. Tham số kỹ thuật (không ảnh hưởng kết luận)

| Tham số | Giá trị | Ý nghĩa |
|---|---|---|
| Lặp lũy thừa cho PCA | Tối đa 5.000 vòng, sai số 10⁻¹⁰ | Tìm vector riêng lớn nhất |
| Số tiến trình | Số nhân − 2; E3 dùng 10 hoặc 5; E6 dùng 6 | Chừa tài nguyên cho máy, giới hạn bộ nhớ |
| Lưu tạm | 25 phần, mỗi phần ≥ 12 tác vụ | Chạy tiếp được khi máy tắt |

## 8. Những chỗ cần bổ sung lý do hoặc kiểm tra

1. **ν = 0,35.** Nêu trong bài rằng nó nằm giữa hai mức của Gnecco và kèm độ nhạy. Với Student-t, Gnecco nêu k tối ưu tỷ lệ với n^(1/(df+1)), tức số mũ khoảng 0,18 khi df = 4,47, nhỏ hơn 0,35. Đây là lập luận trực giác cho ước lượng kiểu Hill, không phải quy tắc cho Ψ.
2. **Khối 20 ngày.** Mã mới chưa chạy khối 10 và 40.
3. **B = 4.999 với Holm.** Thay bằng kết quả E6.
4. **Autoencoder.** Ghi rõ không dò tham số, hoặc mô tả cách dò.
5. **Mốc cắt 2023/2024, ngày bắt đầu mẫu, độ trễ 0–2, số cặp 12/50/100.** Cần tác giả cho biết lý do.
