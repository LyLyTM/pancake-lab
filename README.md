# pancake-lab

Mô phỏng bài báo **"A Four-Thirds Upper Bound for Pancake Sorting"**
(Chaoyang Qin, Xiaoming Sun, Chengu Wang, arXiv:2612.29200, nộp 17/12/2026):
mọi chồng `n` pancake sắp được bằng `(4/3+o(1))n` lần lật tiền tố, cải thiện
hệ số `18/11` (Chitturi et al.) và `8/5` (Amano). Chứng minh dùng
meet-in-the-middle: dựng chồng trung gian giữ một cặp kề mỗi ba pancake từ
mỗi phía (tổng hai cặp trên ba phần tử), còn khoảng `4n/3` cặp phải giải
quyết, chi phí phụ chỉ `o(n)` nhờ tiền tính và thực thi theo lô.

> English summary: a toy-scale simulation of the 4/3 pancake-sorting bound.
> Exact BFS oracle on the pancake graph (n ≤ 9), classical algorithms
> (naive max-to-bottom, adjacency greedy, Chitturi/Amano potential greedy,
> beam search, A* with the gap heuristic), a faithful meet-in-the-middle
> toy (triple-keep pair sets, path count h, bound n+h, order-optimized
> intermediate stack), the Heydari–Sudborough 15n/14 lower-bound family,
> burnt pancakes, and restricted flips.

## Cài đặt những gì

- **Oracle BFS** toàn bộ `S_n` (n ≤ 9): khoảng cách lật chính xác, đường
  kính `f(n)` của pancake graph, phân phối khoảng cách.
- **Thuật toán**: naive đưa max xuống đáy (≤ 2n−3); greedy tạo adjacency
  (delta O(1) mỗi lần lật vì lật `k<n` chỉ đổi đúng một cặp kề); greedy
  giảm potential kiểu Chitturi `(18s+24b)/11` và trọng số Amano
  `16/10` singleton / `21/10` run dài (run cho phép 1 và n cùng một run);
  beam search theo gap heuristic; A* chính xác với gap heuristic
  `n − adjacencies` (admissible vì mỗi lần lật tăng adjacency tối đa 1).
- **Meet-in-the-middle đồ chơi** đúng cấu trúc chứng minh: viết đích Q
  thành triple `xyz`, giữ cặp `yz` từ Q (tập E), ghép `x` với kề tiếp
  trong P (tập F); hợp F ∪ E thành `h` đường đi, cận chi phí `n+h`;
  chồng trung gian M tối ưu hóa thứ tự + hướng các đường bằng khoảng
  cách BFS chính xác, so với khoảng cách trực tiếp `d(P,Q)`.
- **Họ cận dưới** Heydari–Sudborough `(1,7,5,3,6,4,2)` lặp trên các khoảng
  giá trị liên tiếp (cần ≥ `15n/14` lần lật khi `14 | n`).
- **Biến thể**: burnt pancake (có dấu, BFS n ≤ 7), lật giới hạn `k < n`.

## Phát hiện chính (benchmark 15 bảng, ~61 giây)

- **Đường kính chính xác** `f(1..9) = 0,1,3,4,5,7,8,9,10`; `f(n)/n` giảm
  1,167 (n=6) → 1,111 (n=9), đã dưới mốc 4/3 ngay ở quy mô đồ chơi, còn
  khoảng cách trung bình chỉ `0,85n` (n=9) — khoảng trống giữa cận dưới
  13/12 ≈ 1,083 và cận trên 4/3 nằm ở đuôi đối kháng, không ở điển hình.
- **Greedy adjacency thuần là bẫy**: chỉ chọn lần lật tạo cặp đúng mà
  không lập kế hoạch chuỗi thì kẹt vòng gần như 100% (fallback naive),
  tốn `2,7n` ở n=30, tệ hơn cả naive `1,63n`; phá hòa k nhỏ tốt hơn k lớn
  rõ rệt (75 vs 117 lần lật ở n=30). Đúng cảnh báo của bài báo: cặp đúng
  phải được tạo thành chuỗi có kế hoạch.
- **Potential greedy khá hơn nhưng vẫn kẹt**: Chitturi/Amano steepest
  descent đạt `~1,50n` ở n=30–60 nhưng 100% lần chạy phải fallback naive
  ở cuối — potential của chứng minh cần phân tích case, không tự nó
  thành thuật toán greedy. Hill-climbing đối kháng ép Chitturi greedy
  tới `2,17n` (n=24), tệ hơn cả naive bị ép `1,88n`.
- **Beam search theo gaps rất mạnh ở trung bình**: width 16 đạt
  `0,99n` (n=30) → `1,08n` (n=90); width 64 tối ưu 100% ở n=8, width 8
  đã tối ưu 97%. Hill-climbing chỉ ép được beam16 tới `1,29n` — dưới
  mốc 4/3 ngay cả ở instance đối kháng tìm được, nhưng đây là tìm kiếm
  có bộ nhớ, không phải cận chứng minh được.
- **Meet-in-the-middle đồ chơi**: `h ≈ n/3` đúng như chứng minh (n=9:
  h=3,32), cận `n+h` không bao giờ bị vi phạm nhưng lỏng; chi phí tối ưu
  thứ tự M chỉ vượt khoảng cách trực tiếp `+0,5..+1,3` lần lật, và
  **tự do chọn** (offset triple × giữ xy/yz × ghép succ/pred, 12 biến
  thể) đưa overhead về `+0,00` (n=8) / `+0,05` (n=9), 95–100% đạt đúng
  tối ưu trực tiếp. Ngược lại thứ tự đường cố định tốn thêm `+2,4..+3,2`
  — đúng chỗ bài báo phải trả chi phí `o(n)` để sắp xếp các mảnh.
- **Kinh tế adjacency trên đường tối ưu**: 92,2% lần lật tạo một cặp
  đúng, 7,8% trung tính, 0,1% phá cặp; chuỗi tạo adjacency liên tiếp
  dài trung bình 4,87 — hình ảnh "chuỗi" của chứng minh hiện rõ.
- **Gap heuristic gần chặt**: sai số `d − gaps` trung bình 0,515, tối đa
  3, chính xác 53,5% trên toàn bộ S_8; A* mở rộng median chỉ 897 nút ở
  n=15 (so với 15! trạng thái).
- **Họ Heydari–Sudborough**: mẫu n=7 đạt đúng đường kính f(7)=8; beam64
  cho 16/32/63 lần lật ở n=14/28/56 (1,14n/1,14n/1,13n) so với cận dưới
  15/30/60 — họ này thật sự cứng, gần như không có slack cho thuật toán.
- **Burnt pancake**: đường kính đúng `2n` mọi n=2..7, trung bình `1,24n`
  (n=7) — dấu làm bài toán đắt gần gấp đôi ở đuôi.
- **Lật giới hạn k<n**: chỉ tới được `(n−1)!` trạng thái (pancake đáy
  không bao giờ di chuyển), đường kính đúng `f(n−1)`.

## Chạy

```bash
python3 -m unittest discover -s tests   # 26 test
python3 benchmarks/bench_pancake.py     # 15 bảng, ~61 giây
```

Không phụ thuộc thư viện ngoài (chỉ standard library, Python ≥ 3.10).

## Nguồn

- Qin, Sun, Wang. *A Four-Thirds Upper Bound for Pancake Sorting.*
  arXiv:2612.29200 (cs.DM), 17/12/2026. https://arxiv.org/abs/2612.29200
- Các mốc so sánh (5/3 Gates–Papadimitriou/Győri–Turán, 18/11 Chitturi
  et al., 8/5 Amano, cận dưới 17/16, 15/14 Heydari–Sudborough/Peczarski,
  13/12 Shapko, f(18)=20, f(19)=22) theo Bảng 1 và mục 1.1 của bài báo.
