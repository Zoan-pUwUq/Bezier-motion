# Hướng dẫn chạy thực nghiệm mục III

Tài liệu này hướng dẫn chạy lại ba thực nghiệm của mục III trong báo cáo, cách đọc kết quả và các kết luận được phép rút ra. Toàn bộ số liệu được tạo bằng một lệnh, chạy dưới một giây.

| Thực nghiệm | Câu hỏi cần trả lời | Lệnh | Dùng cho |
|---|---|---|---|
| TN1. Độ chính xác | Phương pháp nào chính xác hơn? Bậc hội tụ có đúng lý thuyết không? | `python -m bezier_motion.experiments tn1` | III.2, Bảng 1 |
| TN2. Chi phí | Để đạt cùng ngưỡng sai số, Gauss tiết kiệm bao nhiêu lần tính hàm? | `python -m bezier_motion.experiments tn2` | III.3, Bảng 2 |
| TN3. Cấu hình | Cùng ngân sách, nên tăng số nút Gauss hay số khoảng con? | `python -m bezier_motion.experiments tn3` | III.3, Bảng 3 |

## 0. Chuẩn bị

```bash
cd Bezier-motion                        # thư mục gốc của repo
python3 -m venv .venv                   # chỉ cần lần đầu
source .venv/bin/activate               # Windows PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install -e .              # chỉ cần lần đầu
python -m bezier_motion.experiments --output ket_qua_thuc_nghiem.md
```

- Lệnh cuối chạy cả ba thực nghiệm, in các bảng Markdown ra màn hình và ghi vào `ket_qua_thuc_nghiem.md`. Bỏ `--output` nếu chỉ cần xem. Có thể chạy riêng từng thực nghiệm, ví dụ `python -m bezier_motion.experiments tn2`.
- Luôn chạy từ **thư mục gốc của repo** bằng `python -m ...`. Trên macOS với Python 3.14, cách gọi khác có thể báo `No module named 'bezier_motion'`.
- Thực nghiệm chỉ gồm phép tính, không đo thời gian, nên mọi máy phải cho cùng kết quả ở các chữ số hiển thị. Số liệu trong tài liệu này lấy từ Python 3.14.5, NumPy 2.5.5, SciPy 1.18.1; phiên bản thực tế được in ở dòng đầu kết quả.
- Mã nguồn: [`bezier_motion/experiments.py`](bezier_motion/experiments.py). Các tham số (danh sách m, ngưỡng ε, ngân sách N, số nút q, ngưỡng phân biệt) là các hằng số ở đầu tệp.

## 1. Thiết lập thực nghiệm (mục III.1)

### Đường cong thử nghiệm

| Tên | Điểm điều khiển | Đặc điểm |
|---|---|---|
| `uniform_line` | (0, 0), (1, 0), (2, 0), (3, 0) | $g$ là hằng số; đáp án giải tích $L = 3$ |
| `nonuniform_line` | (0, 0), (0,05; 0), (0,3; 0), (3, 0) | $g$ là đa thức bậc 2; đáp án giải tích $L = 3$ |
| `s_curve` | (0, 0), (0,5; 3), (2,5; −2), (3, 1) | Đường cong phẳng tổng quát |
| `loop` | (0, 0), (3, 4), (−3, 4), (0, 0) | Đường cong khép kín |

### Phương pháp so sánh

| Phương pháp | Độ chuẩn xác | Số lần tính $g$ với $m$ khoảng con |
|---|---:|---:|
| Gauss 1 (chính là công thức trung điểm) | 1 | $m$ |
| Hình thang | 1 | $m + 1$ |
| Simpson | 3 | $2m + 1$ |
| Gauss 2 | 3 | $2m$ |
| Gauss $q$ điểm (chỉ dùng trong TN3) | $2q - 1$ | $qm$ |

### Lời giải tham chiếu và ngưỡng phân biệt

- Hai đường thẳng so với đáp án giải tích $L = 3$.
- `s_curve` và `loop` so với tích phân thích nghi `scipy.integrate.quad`, dung sai yêu cầu 10⁻¹². Dung sai này **không** bảo đảm sai số của tham chiếu đúng bằng 10⁻¹², nên script in thêm ước lượng sai số do `quad` trả về:

  | Đường cong | $L_\text{ref}$ | Ước lượng sai số của `quad` | Nhỏ hơn ngưỡng 10⁻¹¹? |
  |---|---:|---:|---:|
  | `s_curve` | 4,605008567214889 | 5,1·10⁻¹⁴ | đạt |
  | `loop` | 7,390809414777491 | 8,2·10⁻¹⁴ | đạt |

- **Ngưỡng phân biệt** được chọn là 10⁻¹¹: sai số nhỏ hơn được in là `< 10⁻¹¹` và không dùng để xếp hạng. Nếu cột cuối ra **KHÔNG ĐẠT**, dừng lại và không dùng kết quả.

### Tiêu chí đánh giá

- Sai số: $E_L = \lvert L_\text{num} - L_\text{ref}\rvert$.
- Chi phí: **số lần tính $g$**. Không dùng thời gian chạy, vì ở quy mô này thời gian chủ yếu là chi phí cố định của Python, không phản ánh số phép tính.

> **Đoạn cho báo cáo (III.1):** Các phương pháp được đánh giá trên bốn đường cong Bézier bậc ba. Hai đường thẳng có đáp án giải tích $L = 3$; với hai đường cong còn lại, độ dài tham chiếu được tính bằng tích phân thích nghi `quad` với dung sai yêu cầu 10⁻¹², có ước lượng sai số không vượt quá 10⁻¹³. Các sai số nhỏ hơn 10⁻¹¹ được coi là không phân biệt được. Sai số được đo bằng $E_L = \lvert L_\text{num} - L_\text{ref}\rvert$, chi phí bằng số lần tính hàm dưới dấu tích phân $g$.

## 2. TN1. Độ chính xác và bậc hội tụ (mục III.2)

**Chạy:** `python -m bezier_motion.experiments tn1`

**Kết quả cần nhận được (Bảng 1):**

|  | Gauss 1 | Hình thang | Simpson | Gauss 2 |
|---|---:|---:|---:|---:|
| Độ chuẩn xác (lý thuyết) | 1 | 1 | 3 | 3 |
| $E_L$, `uniform_line` ($g$ hằng số, $m = 16$) | 0 | 0 | 0 | 4,4·10⁻¹⁶ |
| $E_L$, `nonuniform_line` ($g$ bậc 2, $m = 16$) | 2,2·10⁻³ | 4,4·10⁻³ | 0 | 4,4·10⁻¹⁶ |
| $E_L$, `s_curve`, $m = 64$ | 9,3·10⁻⁴ | 1,9·10⁻³ | 1,2·10⁻⁸ | 7,7·10⁻⁹ |
| Bậc hội tụ đo được, `s_curve` ($m = 32 \to 64$) | 2,00 | 2,00 | 3,99 | 3,99 |
| Bậc hội tụ đo được, `loop` ($m = 32 \to 64$) | 2,00 | 2,00 | 4,00 | 4,00 |

Script in thêm bảng $E_L$ theo $m = 4 \ldots 256$ trên `s_curve`, dùng để vẽ đồ thị log–log nếu cần, và hai dòng số liệu cho phần nhận xét:

- Ở cùng $m = 64$: hình thang / Gauss 1 = 2,00; Simpson / Gauss 2 = 1,50.
- Gauss 1 / Gauss 2 theo $m$: 7,6·10³ ($m = 16$), 3,0·10⁴ ($m = 32$), 1,2·10⁵ ($m = 64$).

**Cách rút kết luận:**

1. Dòng `nonuniform_line`: Simpson và Gauss 2 có sai số ở mức làm tròn (≤ 10⁻¹⁵), còn Gauss 1 và hình thang khoảng 10⁻³. Vì $g$ là đa thức bậc 2, điều này kiểm chứng độ chuẩn xác 3.
2. Hai dòng bậc hội tụ: khoảng 2 và khoảng 4, phù hợp với lý thuyết đối với hàm đủ trơn.
3. Hai dòng số liệu bổ sung: ở cùng $m$, Gauss chính xác hơn phương pháp cùng bậc; khoảng cách giữa bậc 4 và bậc 2 tăng theo $m$.

> **Đoạn cho báo cáo (III.2):**
> - Simpson và Gauss 2 tích phân đúng hàm $g$ bậc 2 (sai số ở mức làm tròn), kiểm chứng độ chuẩn xác 3. Trên `s_curve` và `loop`, bậc hội tụ đo được phù hợp với lý thuyết đối với hàm đủ trơn.
> - Tại $m = 64$, hai phương pháp bậc 4 chính xác hơn khoảng 10⁵ lần, và khoảng cách này tăng khi $m$ tăng. Ở cùng $m$, Gauss chính xác hơn khoảng 2 lần so với hình thang và 1,5 lần so với Simpson.

**Không viết:** "bậc hội tụ chỉ do độ chuẩn xác quyết định" (đúng khi hàm đủ trơn); "bậc 4 chính xác hơn 10⁵ lần" mà không ghi $m = 64$.

## 3. TN2. Chi phí để đạt ngưỡng sai số (mục III.3)

**Chạy:** `python -m bezier_motion.experiments tn2`

Với mỗi phương pháp và mỗi ngưỡng ε, script tìm số khoảng con $m$ **nhỏ nhất** sao cho $E_L \le \varepsilon$ (nhân đôi $m$ rồi chia đôi khoảng), rồi in số lần tính $g$ tương ứng. Cách tìm này giả định sai số giảm khi $m$ tăng, điều mà bảng chi tiết của TN1 cho thấy là đúng trên các đường cong này.

**Kết quả cần nhận được (`s_curve`):**

| Ngưỡng | Gauss 1 | Hình thang | Simpson | Gauss 2 |
|---|---:|---:|---:|---:|
| ε = 10⁻⁴ | 196 | 278 | 19 | 18 |
| ε = 10⁻⁶ | 1 956 | 2 766 | 43 | 38 |
| ε = 10⁻⁸ | 19 551 | 27 650 | 135 | 120 |
| ε = 10⁻¹⁰ | 195 553 | 276 466 | 421 | 380 |

Bảng 2 trong báo cáo dùng hai dòng ε = 10⁻⁶ và ε = 10⁻¹⁰. Script in thêm bảng tương tự cho `loop` để đối chiếu, và các dòng tính sẵn:

| Ngưỡng | Gauss 2 so với Gauss 1 (`s_curve`) | Gauss 2 tiết kiệm so với Simpson (`s_curve`) | (`loop`) |
|---|---:|---:|---:|
| ε = 10⁻⁶ | ít hơn 51 lần | 12% | 10% |
| ε = 10⁻¹⁰ | ít hơn 515 lần | 10% | 10% |

**Cách rút kết luận:** đọc trực tiếp các dòng trên. Khi siết ngưỡng 100 lần, chi phí của Gauss 1 và hình thang tăng khoảng 10 lần, còn của Simpson và Gauss 2 chỉ tăng khoảng 2–3 lần. Vì vậy ngưỡng càng chặt, lợi thế của phương pháp bậc cao càng lớn.

> **Đoạn cho báo cáo (III.3, chi phí):**
> - So với Gauss 1, Gauss 2 cần ít hơn khoảng 50 lần số lần tính hàm ở ε = 10⁻⁶ và khoảng 515 lần ở ε = 10⁻¹⁰. So với Simpson, Gauss 2 tiết kiệm khoảng 12% (ε = 10⁻⁶) và 10% (ε = 10⁻¹⁰).
> - Ngưỡng càng chặt, lợi thế của phương pháp bậc cao càng lớn.

**Không viết:** "Gauss 2 tiết kiệm 11% so với Simpson" (con số đúng là 12% và 10% ở hai ngưỡng đã chọn); không dùng ngưỡng ε nhỏ hơn 10⁻¹¹.

## 4. TN3. Lựa chọn số nút Gauss và số khoảng con (mục III.3)

**Chạy:** `python -m bezier_motion.experiments tn3`

Script cố định ngân sách $N = q \times m$ và thay đổi $q \in \{1, 2, 4, 8, 16\}$. Ô **in đậm** là cấu hình tốt nhất; nếu nhiều ô cùng dưới ngưỡng thì tất cả được in đậm vì không phân biệt được.

**Kết quả cần nhận được:**

Ngân sách $N = 32$ (Bảng 3 trong báo cáo):

| Đường cong | q = 1 (m = 32) | q = 2 (m = 16) | q = 4 (m = 8) | q = 8 (m = 4) | q = 16 (m = 2) |
|---|---:|---:|---:|---:|---:|
| `s_curve` | 3,7·10⁻³ | 2,0·10⁻⁶ | 9,8·10⁻⁷ | **1,7·10⁻⁸** | 3,6·10⁻⁸ |
| `loop` | 4,2·10⁻³ | 5,1·10⁻⁷ | 4,9·10⁻⁹ | 1,4·10⁻¹¹ | **< 10⁻¹¹** |

Ngân sách $N = 128$:

| Đường cong | q = 1 (m = 128) | q = 2 (m = 64) | q = 4 (m = 32) | q = 8 (m = 16) | q = 16 (m = 8) |
|---|---:|---:|---:|---:|---:|
| `s_curve` | 2,3·10⁻⁴ | 7,7·10⁻⁹ | **< 10⁻¹¹** | **< 10⁻¹¹** | **< 10⁻¹¹** |
| `loop` | 2,6·10⁻⁴ | 2,0·10⁻⁹ | **< 10⁻¹¹** | **< 10⁻¹¹** | **< 10⁻¹¹** |

**Cách rút kết luận:**

1. Đi từ trái sang phải mỗi hàng: sai số giảm mạnh khi tăng $q$, dù tổng số lần tính $g$ không đổi.
2. Với $N = 32$: `s_curve` tốt nhất tại $q = 8$, và $q = 16$ (chỉ còn $m = 2$) lại kém hơn; `loop` tốt nhất tại $q = 16$.
3. Với $N = 128$: từ $q = 4$ sai số đã nhỏ hơn ngưỡng phân biệt trên cả hai đường cong.

> **Đoạn cho báo cáo (III.3, cấu hình):**
> - Cùng ngân sách, tăng số nút $q$ hiệu quả hơn tăng số khoảng con $m$ (§6.4.4). Tuy nhiên không nên giảm $m$ quá mức: với `s_curve` ở $N = 32$, $q = 16$ (chỉ còn $m = 2$) kém hơn $q = 8$.
> - Với ngân sách $N = 128$, từ $q = 4$ sai số đã nhỏ hơn ngưỡng phân biệt 10⁻¹¹.

**Không viết:** "nên dùng 4–8 nút" như một quy tắc chung (với `loop` ở $N = 32$, $q = 16$ tốt nhất); không xếp hạng giữa các ô `< 10⁻¹¹`. Ô `loop`, $q = 8$, $N = 32$ (1,4·10⁻¹¹) chỉ vừa trên ngưỡng, không nên dựa vào nó để kết luận.

## 5. Kết luận (mục III.4)

> - **Độ chính xác:** bậc hội tụ đo được phù hợp với lý thuyết đối với hàm đủ trơn; trong cùng một bậc, Gauss chính xác hơn.
> - **Hiệu quả:** để đạt cùng ngưỡng sai số, Gauss 2 tiết kiệm từ hàng chục đến hàng trăm lần phép tính so với Gauss 1 và hình thang, và khoảng 10–12% so với Simpson.
> - **Cấu hình:** trên các đường cong và ngân sách đã khảo sát, tăng số nút Gauss hiệu quả hơn tăng số khoảng con. Ở $N = 32$, số nút tốt nhất là 8 (`s_curve`) và 16 (`loop`); ở $N = 128$, 4 nút đã đủ. Kết quả này không khái quát cho mọi bài toán.

## 6. Kiểm tra trước khi đưa số liệu vào báo cáo

- [ ] Bảng kiểm tra tham chiếu (III.1) có hai dòng **đạt**.
- [ ] Các số trong báo cáo trùng với kết quả chạy lại (hai chữ số có nghĩa) và với các bảng trong tài liệu này.
- [ ] Các ô `< 10⁻¹¹` được giữ nguyên, không thay bằng số cụ thể.
- [ ] Mỗi kết luận nêu rõ phạm vi: đường cong, giá trị $m$, ngưỡng ε hoặc ngân sách $N$ đã dùng.
- [ ] Phiên bản Python, NumPy, SciPy (dòng đầu tệp kết quả) được ghi vào phụ lục.
