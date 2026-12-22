# treepack-lab — đóng gói cây trên lattice siêu khối: cận D/(2D−1) chạm được, entropy quyết định pha đối xứng hay tinh thể

Mô phỏng chính xác quy mô nhỏ bài toán của **Maximum-density
tree-packing configurations in hypercubic lattices** (Yejia Chen,
Hai-Jun Zhou, [arXiv:2612.33817](https://arxiv.org/abs/2612.33817),
nộp 21/12/2026). Chỉ đọc abstract nên đây là **tái dựng tường minh**,
không phải tái lập bài báo. Abstract công bố: ô chỉ đổi trạng thái khi
có tối đa một hàng xóm bị chiếm, nên các ô chiếm tổ chức thành thành
phần dạng cây không vòng; mật độ cực đại D/(2D−1) đạt được trên
lattice siêu khối D chiều; ở D≥3 cấu hình cực đại có trật tự tinh thể
tầm xa phá đối xứng hai sublattice, trật tự này còn ở lattice vuông
hai lớp nhưng bị pha đối xứng suy biến lấn át ở D=2 một lớp.

Mô hình ở đây: cấu hình là tập ô chiếm sao cho đồ thị cảm sinh là
rừng (mỗi thành phần là cây). Đếm cạnh cho thấy cận tổng quát theo
bậc: đồ thị chính quy bậc d có mật độ ≤ d/(2d−2) (d=2D cho lại
D/(2D−1); lattice vuông hai lớp d=5 cho 5/8), và đẳng thức đòi hỏi
mọi ô trống độc lập từng đôi một (không hai ô trống kề nhau) cùng bậc
trung bình của ô chiếm tiến tới 2. Lab kiểm chứng các điều kiện đẳng
thức đó, đếm chính xác cấu hình theo mất cân bằng sublattice
(imbalance = số ô chiếm sublattice chẵn − lẻ) bằng branch-and-bound
và slice-DP theo profile liên thông, rồi đối chứng greedy, ủ nhiệt và
động lực học ràng buộc động học.

## Phát hiện chính (quy mô nhỏ, kiểm chứng được)

- **Cận chạm đúng ở hệ đủ dài, hụt ở torus nhỏ/lẻ.** Slice-DP chính
  xác: trụ 6×12 (wrap một chiều) vmax=48/72 đúng 2/3 với 8.734.680
  cấu hình tối ưu; hộp hai lớp 4×2×4 và 4×2×8 đạt 20/32 và 40/64
  đúng 5/8. Ngược lại torus 4×4 chỉ 10/16, 5×5 là 16/25, 3×3×3 sụp
  xuống 13/27=0,4815 vì chu trình lẻ phá tính hai phía; trụ rộng 4
  dài 12 cũng chỉ 30/48=0,625. Biên mở thổi phồng: 6×6 mở 26/36,
  3×3×3 mở 18/27.
- **Entropy: D=2 đỉnh ở đối xứng, hai lớp đỉnh lệch tâm — đúng dấu
  hiệu của abstract.** Ở mật độ tối ưu, phân phối imbalance của trụ
  6×6 và 6×12 đều đạt đỉnh tại imb=0 (tỉ lệ imb=0 là 0,164 rồi
  0,109 khi dài gấp đôi), trong khi hộp hai lớp 4×2×4 ở v=20 có đỉnh
  tại imb=±4 (5.542 cấu hình mỗi phía so 5.068 tại 0). Mean|imb| ở
  tối ưu tăng theo kích thước ở cả hai hệ (D=2: 3,91→6,03; hai lớp:
  4,10→7,28) nên mất cân bằng điển hình tăng nhưng chậm hơn tuyến
  tính. Torus 4×4 là ngoại lệ hữu hạn: cả 8 cấu hình tối ưu đều
  |imb|=6, trong khi ở v=8 phân phối đỉnh tại 0 (1.128/4.090).
- **Điều kiện đẳng thức hiện rõ trong ủ nhiệt.** Torus 6×6×6 ủ nhiệt
  đạt 129/216=0,597 (cận 0,600) với imb=+85, bậc trung bình 1,98,
  và 84/87 ô trống có đủ 6 hàng xóm chiếm; hai lớp 8×8×2 đạt
  79/128=0,617 (cận 0,625), imb=−43, 44/49 ô trống có đủ 5 hàng xóm
  chiếm. D=2 cũng tìm được cấu hình lệch (12×12: 95/144, imb=−15)
  nhưng lệch yếu hơn hẳn — cấu hình tinh thể tồn tại ở D=2, chỉ là
  entropy không ưu ái chúng. Lưu ý cấu hình ủ nhiệt còn chu trình
  (e=v−1 nhưng nhiều thành phần); repair tham lam mất thêm vài ô.
- **Xây dựng tuyến tính chỉ chạy ở D=2.** Mẫu (x+2y) mod 3 ∈ {0,1}
  cho mật độ đúng 2/3, ô trống độc lập, thành phần là đường đi trên
  hộp mở — nhưng trên torus các đường đóng thành chu trình (e=v,
  mỗi thành phần đúng một vòng). Sọc 2/3 cùng mật độ nhưng e=144 so
  96 và 48 cặp trống kề nhau. Quét toàn bộ 250 dạng tuyến tính mod 5
  chiếm 3/5 dư trên hộp mở 10³: **0 dạng là rừng** — cấu hình cực
  trị D=3 không phải mẫu tuyến tính đơn giản.
- **Ràng buộc động học làm hệ kẹt xa dưới cận.** Greedy thêm ô không
  tạo chu trình bão hoà ở 0,604 (12×12), 0,472 (6³), 0,528 (hai
  lớp); greedy kinetic (chỉ thêm khi ≤1 hàng xóm chiếm) thấp hơn
  hẳn: 0,516 / 0,434 / 0,468. Động lực học lật ô ≤1 hàng xóm chiếm
  từ trạng thái trống tốt nhất ở xác suất gỡ q≈0,1 (0,557 / 0,470 /
  0,494) — gỡ thỉnh thoảng giúp thoát bẫy, gỡ quá nhiều lại phá mật
  độ. Từ trạng thái đầy, hệ **đóng băng hoàn toàn**: 0 ô lật được.
- **Cấu trúc cực trị D=3 là "hub + lá".** Sau repair, cấu hình 6³ có
  35 ô cô lập, 59 lá, và các hub bậc 5–6; mẫu modular D=2 thì ngược
  lại: 81/96 ô bậc đúng 2 (đường đi). Hai cơ chế chạm cận khác hẳn
  nhau: đường đi đối xứng ở D=2, tinh thể hub–lá phá đối xứng ở D=3.

## Chạy

```bash
python3 -m unittest discover -s tests   # 24 test
python3 -m benchmarks.bench             # 8 bảng, ~38 giây
```

Thư viện chuẩn thuần. `treepack/core.py` gồm: lattice torus/mở nhiều
chiều, thống kê chẩn đoán cực trị, branch-and-bound tối ưu + census
theo (v, imbalance), slice-DP profile liên thông đếm chính xác cấu
hình dải/hộp dài (có tỉa đuôi dưới, đã đối chiếu không tỉa), xây dựng
sublattice/modular/sọc, greedy rừng vs kinetic, ủ nhiệt phạt chu
trình + repair, và động lực học ràng buộc động học.

## Giới hạn

Chỉ đọc abstract; định nghĩa pha, cách đếm entropy và xây dựng cực
trị của bài báo có thể khác tái dựng này. Mọi kết quả là hữu hạn:
torus lẻ phá tính hai phía, biên mở thổi phồng mật độ, và đỉnh
entropy lệch tâm ở hai lớp mới thấy ở hộp 32–64 ô. Ủ nhiệt cho cận
dưới heuristic, không phải chứng minh tối ưu.

## English summary

Small-scale exact simulation of maximum-density tree packing on
hypercubic lattices (arXiv:2612.33817, abstract only, explicit
reconstruction). Occupied sites must induce a forest; a degree count
gives density ≤ d/(2d−2) for d-regular lattices, i.e. D/(2D−1)
hypercubic and 5/8 for the two-layer square lattice, with equality
forcing independent empty sites and mean occupied degree → 2.
Slice-DP over connectivity profiles counts configurations exactly by
sublattice imbalance: a 6×12 cylinder hits 2/3 with imbalance
distribution peaked at 0, while two-layer boxes hit 5/8 with the peak
shifted to ±4 — mirroring the abstract's symmetric vs crystalline
phases. Annealing near the bound shows almost every empty site fully
surrounded and strong imbalance in 3D/two-layer but weak in 2D; no
linear mod-5 pattern is a forest in 3D; kinetically constrained
dynamics saturates far below the bound and freezes completely from
the full configuration.
