# hmorder-lab — Trung bình điều hoà cấp phần tử: vì sao A₅ là ngưỡng của tính không giải được?

Lab mô phỏng chính xác (thư viện chuẩn Python, số học `Fraction`) lấy cảm hứng từ
Khawar Mehmood, *Nonsolveable groups and the harmonic mean of element orders*
(arXiv:2612.36923, nộp 22/12/2026). **Chỉ abstract được đọc**: lab không tái lập
chứng minh của tác giả (bound số lớp Fulman–Guralnick, Laffey, Burness–Scott).
Mọi con số dưới đây do benchmark của repo này tính ra từ phân phối cấp phần tử
exact của các nhóm dựng tường minh.

Với nhóm hữu hạn `G`, đặt `m(G) = Σ_{x∈G} 1/o(x)` và `hm(G) = |G|/m(G)` —
trung bình điều hoà của cấp các phần tử. Abstract khẳng định: mọi nhóm không
giải được có `hm(G) ≥ 1800/599 = hm(A₅)`, đẳng thức chỉ A₅; mọi nhóm không
giải được còn lại có `hm(G) ≥ 600/179 = hm(S₅)`, đẳng thức chỉ S₅; nhóm giải
được cấp chia hết cho 15 với `hm(G) ≤ 40/13` thì đẳng cấu D₃₀ hoặc D₆₀
(ký hiệu D₂ₘ = nhóm nhị diện cấp 2m trong lab này).

## Mô hình lab

- Mọi nhóm được biểu diễn bằng **phân phối cấp phần tử exact** `{cấp: số phần tử}`;
  `m`, `hm`, trung bình cộng, số mũ, tỉ trọng involution đều là `Fraction`.
- Họ nhóm dựng tường minh: Sₙ/Aₙ theo kiểu chu trình (đếm tổ hợp exact, tới n=10),
  cyclic theo ước + φ, nhị diện D₂ₘ, dicyclic Q₄ₘ, abelian sơ cấp và kiểu abelian
  (tích trực tiếp = chập lcm của phân phối), **mọi** tích nửa trực tiếp
  Cₙ ⋊ Cₘ (n≤30, m≤12, mọi tác động) liệt kê phần tử, AGL(1,p), Heisenberg mod p,
  và GL/SL/PSL/PGL(2,p) với p ≤ 11 liệt kê ma trận (PSL/PGL qua cấp của lớp kề).
- Census 883 nhóm dựng được, cờ giải được/không giải được gắn theo cấu trúc dựng
  (Aₙ/Sₙ n≥5, ma trận p≥5, tích trực tiếp của chúng là không giải được).

## Phát hiện chính (số exact từ `benchmarks/bench.py`, 8 bảng, ~0,7 giây)

1. **Hai ngưỡng khớp tuyệt đối ở cấp phân phối.** A₅: `{1:1, 2:15, 3:20, 5:24}`,
   `m = 599/30`, `hm = 1800/599 ≈ 3,005008`. S₅: `{1:1, 2:25, 3:20, 4:30, 5:24, 6:20}`,
   `hm = 600/179 ≈ 3,351955`. PSL(2,5) cho phân phối trùng hệt A₅ và PGL(2,5)
   trùng hệt S₅ khi liệt kê ma trận độc lập — hai đường dựng khác nhau, một đáp án.
2. **Census không giải được: 0 vi phạm, và khoảng trống thật.** Trong 43 nhóm
   không giải được của census, không nhóm nào dưới `1800/599` và không nhóm nào
   nằm strictly giữa hai ngưỡng. Thứ tự đầu bảng: A₅ = PSL(2,5) `3,005` <
   S₅ = PGL(2,5) `3,352` < PSL(2,7) `1764/499 ≈ 3,535` < A₆ `2700/761 ≈ 3,548` <
   A₅×C₂ `1200/337 ≈ 3,561` < S₅×C₂ `3,672` < S₆ `4,023`. Khe A₅→S₅ là ×1,115,
   khe S₅→nhóm kế tiếp chỉ ×1,055 — ngưỡng thứ hai "chật" hơn ngưỡng đầu.
   Đáng chú ý A₅×C₂ (cấp 120, bằng S₅) đã vượt S₅: nhân thêm một C₂ đắt hơn
   mở rộng A₅ thành S₅.
3. **Phổ giải được có khe quanh A₅, và 3 là điểm tụ từ dưới.** (C₃)ᵏ có
   `hm = 3^(k+1)/(3^k+2) → 3⁻` (k=8: `19683/6563 ≈ 2,999086`); Q₁₂ và
   C₃ ⋊ C₄ đạt `hm = 3` đúng tuyệt đối. Trong census, **không nhóm giải được
   nào có hm trong (3, 144/47)** — giá trị giải được nhỏ nhất trên 3 là
   `144/47 ≈ 3,0638` (C₁₂ ⋊ C₂, tác động u=5), rồi D₆₀ `40/13 ≈ 3,0769`.
   A₅ tại `3,005008` nằm lọt trong khe phổ giải được của census: ngay trên
   điểm tụ 3 của họ (C₃)ᵏ, dưới mọi giá trị giải được > 3 quan sát được.
   (Đây là quan sát census, không phải định lý — nhưng nó cho thấy ngưỡng
   1800/599 không phải số tuỳ tiện: nó nằm trong một khe phổ thật ở quy mô này.)
4. **Khẳng định "chia hết cho 15" khớp census.** Nhóm giải được cấp chia hết
   cho 15 với `hm ≤ 40/13` trong census chỉ gồm D₃₀ (`20/7 ≈ 2,857`), D₆₀
   (`40/13`), và các bản dựng đẳng cấu của chúng (C₁₅ ⋊ C₂, C₃₀ ⋊ C₂,
   D₃₀×C₂ — phân phối trùng D₆₀ vì m=15 lẻ). Xếp mọi nhóm census cấp chia hết
   cho 15 theo hm: D₃₀ `2,857` < A₅ `3,005` < D₆₀ `3,077` < D₆₀×C₂ `3,2` <
   S₅ `3,352` — A₅ là nhóm không giải được duy nhất chen giữa hai nhóm nhị diện.
5. **Tích trực tiếp luôn tăng hm, tăng nghiêm ngặt.** Vì `1/lcm(a,b) ≤ 1/a`
   và bất đẳng thức nghiêm ngặt tại phần tử đơn vị của thừa số thứ hai,
   `hm(G×H) > hm(G)` với mọi H không tầm thường — kiểm chứng trên lưới
   5 nhóm gốc × C₂..C₇. Mức tăng phụ thuộc tính nguyên tố cùng nhau của cấp:
   A₅×C₇ nhảy `3,005 → 11,327` (7 nguyên tố cùng mọi cấp phần tử A₅ nên mọi
   cấp nhân 7), trong khi (C₃)³×C₃ chỉ `2,793 → 2,928` (lcm nuốt gần hết).
   Hệ quả: nhóm không giải được tối thiểu theo hm không thể có thừa số trực
   tiếp tầm thường — cấu trúc tối thiểu phải "nguyên khối" như A₅/S₅.
6. **Tăng trưởng theo họ.** hm(Aₙ): `3,005 / 3,548 / 4,450 / 5,561 / 6,931 / 8,172`
   (n=5..10), hm(Sₙ) luôn cao hơn nhưng tỉ lệ co dần. Nhị diện D₂ₘ → 4 từ dưới
   (nửa phần tử là phản xạ cấp 2 kéo E[1/o] về 1/4; D₂₀₀₀ đạt `3,933`) nhưng
   không đơn điệu theo m: D₄₂ `3,089` > D₆₀ `3,077` — số ước của m quan trọng
   hơn độ lớn m. Cyclic C_p có `hm = p²/(2p−1) ~ p/2` (C₁₃: `6,76`), C₂₁₀ đạt
   `980/39 ≈ 25,13`: nhóm giải được vượt ngưỡng A₅ dễ dàng, ngưỡng chỉ là
   điều kiện cần cho không giải được, không phải đặc trưng.
7. **Cái gì kéo hm xuống thấp là phần tử cấp nhỏ, không phải số mũ.**
   A₅: 60% phần tử cấp ≤3, involution + đơn vị đóng góp `255/599 ≈ 42,6%`
   của m, AM/HM chỉ `1,170`. D₆₀ có cùng số mũ 30 nhưng AM/HM `2,714` và
   involution đóng góp `84,6%` của m — hm gần A₅ vì một lý do hoàn toàn khác
   (nửa nhóm là phản xạ). (C₃)⁶ đạt hm `2,992` với AM/HM `1,002` và đóng góp
   involution `0,4%`: ba cơ chế khác nhau (đối xứng đơn giản, phản xạ,
   p-nhóm sơ cấp) cùng cho hm ≈ 3.
8. **Nhóm con/thương không đơn điệu; hm nguyên hiếm.** S₅ `3,352` → thương C₂
   `1,333`; SL(2,5) `600/131 ≈ 4,580` → thương PSL(2,5) `3,005`; GL(2,5)
   `5,597` → PGL(2,5) `3,352`. Nhóm con của A₅ đều thấp hơn A₅ (D₁₀ `2,326`,
   C₅ `2,778`, A₄ `2,323`) nhưng đó không phải quy luật chung của thương.
   Giá trị hm nguyên trong census: chỉ `{1, 2, 3, 5, 6, 8, 9, 10, 12}` trên
   18/883 nhóm — hm = 3 đạt được (Q₁₂) nhưng hm = 4 và 7 không xuất hiện.

## Chạy thử

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -m benchmarks.bench             # 8 bảng exact, ~0,7 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Exact laboratory for the harmonic mean of element orders, inspired by
arXiv:2612.36923 (abstract only; the author's proof is not reproduced).
Groups are explicit constructions with exact element-order distributions
(cycle types for S_n/A_n, all small semidirect products C_n ⋊ C_m,
enumerated GL/SL/PSL/PGL(2,p), dihedral/dicyclic/abelian families,
direct products by lcm-convolution). In an 883-group census, no
nonsolvable group lies below hm(A5) = 1800/599 or strictly between
hm(A5) and hm(S5) = 600/179; the next values are PSL(2,7) ≈ 3.535,
A6 ≈ 3.548, A5×C2 ≈ 3.561. The solvable spectrum has a gap (3, 144/47)
around A5, with (C3)^k → 3 from below and Q12 attaining hm = 3 exactly.
Direct products strictly raise hm (A5×C7 jumps to 11.33), dihedral
groups tend to 4 non-monotonically, and the divisible-by-15 claim
matches the census exactly (only D30/D60 and isomorphic builds).
