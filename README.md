# chiralagl-lab

Nhóm con của nhóm affine một chiều `AGL(1, F_q)` và các cặp phần tử
sinh kiểu rotation của đa diện chiral, census exact ở quy mô nhỏ:
liệt kê mọi nhóm con, lớp liên hợp, dạng trường con
`F_{p^e'} ⋊ H`, và phân loại chiral/đối ngẫu của các cặp sinh bằng
kiểm tra mở rộng đồng cấu exact.

**English summary.** Exact census of subgroups of `AGL(1, F_q)` and
their rank-3 rotation-generator pairs, self-formalised from the
abstract of Shen (arXiv:2612.40429). Subgroups are enumerated
structurally — additive subspace `V`, cyclic multiplier group `H`,
coset parameter `b0` with a norm condition — for `q <= 32` (407
subgroups, 16 conjugacy classes at `q=32`), cross-checked against
brute-force closure enumeration for `q <= 9`. Normal subgroups are
exactly the full-translation groups `F_q ⋊ H`; exotic classes with no
subfield-form conjugate are mostly point stabilisers `V=0`, plus pure
translation subspaces that scalar multiplication cannot conjugate to a
subfield (five classes of order 4 and five of order 8 at `q=32`). A
lab rotation pair `(x, y)` generates `G`, has `ord(x), ord(y) >= 3`,
`ord(x*y) = 2` and `<x> ∩ <y> = {1}`; in the census `q <= 19` such
pairs exist **only** for subfield-form groups `F_m ⋊ C_d`, with
multipliers forced to `(a, -a^-1)` (odd `p`) or `(a, a^-1)` (`p=2`),
type `(d, d)` unless `d ≡ 2 (mod 4)`, when it is `(d, d/2)` and its
swap. Pair count is `m(m-1)` times the admissible multipliers.
Chirality and duality are decided by exact homomorphism-extension
search and match Frobenius-power formulas in all 18 census groups:
reflexible iff `p^j ≡ -1 (mod d)` for some `j`; proper/improper
self-duality iff `p^j ≡ d/2 ∓ 1 (mod d)` (odd `p`), while in
characteristic 2 improper duality always holds and proper duality is
the reflexible condition. Isomorphism classes of pairs number
`phi(d)/ord_p(d)`, doubled when `d ≡ 2 (mod 4)` — the totient enters
exactly as the abstract suggests, quotiented by the Frobenius orbit.
Pure standard library; 25 unit tests; benchmark of 10 tables in about
22 seconds.

## Nguồn và phạm vi

- Bài báo: Yufeng Shen, *Chiral Polyhedra from Subgroups of
  AGL(1, F_q)*, arXiv:2612.40429 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.40429
- Chỉ đọc abstract của bài báo trên. Abstract khẳng định: mọi đa
  diện trừu tượng chiral có nhóm tự đẳng cấu đẳng cấu với nhóm con
  của `AGL(1, F_q)` đều có rank 3, nhóm liên hợp trong `AGL(1, F_q)`
  với một nhóm con chuẩn tắc `F_{p^e'} ⋊ H` của `AGL(1, F_{p^e'})`
  trên trường con; có điều kiện số học cần/đủ để `F_{p^e} ⋊ H` là
  nhóm tự đẳng cấu đầy đủ của một đa diện chiral; tính tự đối ngẫu
  (properly/improperly/non-self-dual) được xác định và số lớp đẳng
  cấu/đối ngẫu đếm theo hàm Euler `phi` (khẳng định tác giả).
- Lab này **không** tái lập điều kiện số học cần/đủ, tiêu chuẩn tự
  đối ngẫu hay công thức đếm của bài báo. Nó tự hình thức hoá từ
  nguyên lý đầu tiên: census mọi nhóm con của `AGL(1, F_q)` với
  `q <= 32`, lớp liên hợp và dạng trường con; và "cặp rotation" theo
  quy ước chuẩn rank 3 của lab (sinh toàn nhóm, bậc hai phần tử
  `>= 3`, tích bậc 2, giao hai nhóm cyclic tầm thường), với
  chiral/đối ngẫu quyết định bằng tồn tại tự đẳng cấu của nhóm gửi
  `(x, y)` tới `(x^-1, y^-1)` / `(y, x)` / `(y^-1, x^-1)`, kiểm tra
  exact bằng duyệt đồ thị Cayley. Các công thức dạng đóng dưới đây
  là công thức của lab, đã đối chiếu khớp census exact, không phải
  định lý của bài báo và chưa có chứng minh hình thức kèm theo.

## Phát hiện chính (census exact)

- **Nhóm con**: `q=8`: 25 nhóm con/6 lớp liên hợp; `q=9`: 48/10;
  `q=16`: 138/14; `q=25`: 250/19; `q=27`: 268/12; `q=32`: 407/16.
  Trường nguyên tố: đúng `2*tau(q-1)` lớp (`V=0` hoặc `V=F_q` cho
  mỗi ước `d` của `q-1`). Liệt kê cấu trúc khớp brute-force đóng
  nhóm con tại mọi `q <= 9`.
- **Chuẩn tắc và dạng trường con**: nhóm con chuẩn tắc của
  `AGL(1, F_q)` đúng là các nhóm tịnh tiến đầy đủ `F_q ⋊ H` (cộng
  nhóm tầm thường) trong toàn census — ví dụ `q=16` bậc chuẩn tắc
  `1, 16, 48, 80, 240`. Lớp không có liên hợp dạng trường con
  `F_{p^e'} ⋊ H` chủ yếu là ổn định tử điểm `V=0`; phần còn lại là
  không gian con cộng tính thuần tịnh tiến không liên hợp được về
  trường con bằng nhân vô hướng: `q=16` có 2 lớp bậc 4 như vậy,
  `q=32` có 5 lớp bậc 4 và 5 lớp bậc 8 (155 không gian con 2 chiều
  trên `F_2` tách thành 5 quỹ đạo nhân vô hướng), `q=27` có lớp
  `V` bậc 9, `d=2` bậc 18 không dạng trường con.
- **Chỉ dạng trường con mới có cặp rotation**: tại mọi `q <= 19`,
  mọi lớp nhóm có cặp rotation đều có liên hợp dạng `F_m ⋊ C_d`
  (`m = p^e'`, `d | m-1`); nhóm cyclic `V=0`, nhóm tịnh tiến thuần
  và nhóm exotic đều không có cặp nào. Điều kiện cần theo đặc số:
  `p` lẻ thì `d` chẵn `>= 4`, `p=2` thì `d` lẻ `>= 3`.
- **Kiểu bị ép bởi `d`**: hệ số nhân của cặp là `(a, -a^-1)` khi
  `p` lẻ, `(a, a^-1)` khi `p=2` (vì `ord(x*y)=2`). Kiểu
  `(ord x, ord y)` là `(d, d)`, trừ `d ≡ 2 (mod 4)` cho
  `(d, d/2)` và hoán vị — ví dụ `q=19, d=18`: kiểu `(18, 9)/(9, 18)`;
  `q=13, d=12`: `(12, 12)`. Số cặp đúng bằng `m(m-1)` nhân số hệ số
  nhân khả thi (chọn phần tịnh tiến của `y` trùng điểm cố định của
  `x` là lựa chọn duy nhất bị loại).
- **Chiral ⟺ Frobenius không chạm `-1`**: cặp reflexible (có tự
  đẳng cấu gửi `(x,y)` tới `(x^-1,y^-1)`) đúng khi tồn tại `j` với
  `p^j ≡ -1 (mod d)`, khớp cả 18 nhóm census. Ví dụ reflexible:
  `(p,d) = (2,3), (3,4), (2,5)`; chiral: `(5,4), (3,8), (2,7),
  (2,15), (13,12)`. Ngoài census, công thức dự đoán `(5,6)`
  reflexible nhưng không tự đối ngẫu.
- **Đối ngẫu cũng là lũy thừa Frobenius**: `p` lẻ, properly
  self-dual đúng khi `p^j ≡ d/2-1 (mod d)`, improperly đúng khi
  `p^j ≡ d/2+1 (mod d)`; `p=2` thì improperly luôn đúng và properly
  trùng điều kiện reflexible. Hệ quả ngược trực giác: `4 | d` không
  đủ cho properly self-dual — `q=13, d=12` và `q=17, d=8/16` đều
  non-self-dual, trong khi `q=9, d=8` properly vì `3 ≡ d/2-1`.
- **Số lớp đẳng cấu theo `phi`**: số lớp cặp dưới `Aut(G)` đúng
  bằng `phi(d)/ord_p(d)`, nhân đôi khi `d ≡ 2 (mod 4)` (hai hướng
  khác kiểu không đẳng cấu được): `q=16, d=15`: `8/4 = 2`;
  `q=8, d=7`: `6/3 = 2`; `q=19, d=18`: `2*6 = 12`; trường nguyên tố
  `ord_p(d)=1` nên đúng `phi(d)` (nhân đôi khi `d ≡ 2 mod 4`).
  Đây là dạng "đếm theo hàm Euler" của abstract, với thương bởi
  quỹ đạo Frobenius.
- **Ablation điều kiện cặp**: bỏ `ord(x*y)=2` là phá vỡ lớn nhất
  (`q=8`: 336 → 2016 cặp; `q=13, d=12`: 624 → 13728); bỏ điều kiện
  giao tầm thường không thêm cặp nào trong census; bỏ điều kiện
  sinh chỉ thêm cặp khi `d` có ước con khả thi (`q=9, d=8`:
  288 → 432, phần thêm sinh nhóm con `F_9 ⋊ C_4`); hạ bậc tối
  thiểu xuống 2 mở ra họ dihedral `F_q ⋊ C_2` kiểu `(q, 2)`
  (`q=5`: 40 cặp) mà quy ước rank 3 loại bỏ.

## Cài đặt và chạy

Chỉ dùng thư viện chuẩn Python 3.10+.

```bash
python3 -m unittest discover -s tests   # 25 test, ~20 giây
python3 -m benchmarks.bench             # 10 bảng census, ~22 giây
```

Cấu trúc:

- `chiralagl/core.py` — trường hữu hạn `F_{p^e}` (đa thức bất khả
  quy tự tìm, bảng cộng/nhân), nhóm `AGL(1, F_q)` với nhóm con dạng
  bitmask, liệt kê nhóm con cấu trúc + brute-force đối chiếu, lớp
  liên hợp, dạng trường con, cặp rotation, kiểm tra mở rộng đồng
  cấu, và các công thức dự đoán dạng đóng.
- `tests/test_chiralagl.py` — 25 test: tiên đề trường, không gian
  con (Gaussian binomial), census nhóm con/lớp, chuẩn tắc, exotic
  `q=32`, kiểu cặp, tiêu chuẩn chiral/đối ngẫu/`phi`, ablation.
- `benchmarks/bench.py` — 10 bảng: census nhóm con tới `q=32`, bậc
  lớp liên hợp, chuẩn tắc/exotic, census cặp tới `q=19`, đối chiếu
  công thức, bảng `phi(d)/ord_p(d)`, lưới cờ chiral/đối ngẫu dự
  đoán, ablation, phổ hệ số nhân theo `d`, quỹ đạo không gian con.

## Giới hạn và hướng v0.2

- Chưa đọc toàn văn: điều kiện số học cần/đủ cho nhóm tự đẳng cấu
  đầy đủ, quy ước properly/improperly self-dual và công thức đếm
  gốc của tác giả chưa được đối chiếu; quy ước cặp rotation của lab
  có thể lệch quy ước phần tử sinh của bài báo (ví dụ bậc tối thiểu,
  vai trò của `x*y`).
- Census cặp exact dừng ở `q <= 19` (kiểm tra tự đẳng cấu cho từng
  cặp); các giá trị `q` lớn hơn trong bảng 6–7 là dự đoán công thức
  của lab, chưa kiểm chứng exact.
- v0.2 dự kiến: đọc toàn văn đối chiếu điều kiện gốc; chứng minh
  máy/hình thức hoá vì sao tự đẳng cấu của `F_m ⋊ C_d` tác động lên
  `H` qua lũy thừa Frobenius; census cặp `q=23, 25, 27, 32` bằng
  phá đối xứng quỹ đạo thay vì từng cặp; đếm lớp đối ngẫu (gộp cặp
  với đối ngẫu của nó) theo `phi`; mở rộng sang `AGL(1, F_q)` với
  `q` nguyên tố lớn bằng công thức và kiểm chứng chọn lọc.
