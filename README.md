# Bézier Motion Lab

Đồ án môn **Tính toán khoa học**: mô phỏng chuyển động trên một đường cong Bézier bậc ba (cubic Bézier curve) và khảo sát ảnh hưởng của phương pháp tích phân số (numerical integration) đến chất lượng chuyển động. Cơ sở lý thuyết là Mục 6.4, *Methods Based on Precision*, trong giáo trình của Holmes [1].

Hai điểm chuyển động trên cùng một đường cong và cùng về đích sau thời gian $T$:

- **Cam — tham số đều (uniform parameter):** tham số $t$ tăng tuyến tính theo thời gian; tốc độ thực nói chung thay đổi.
- **Xanh dương — tra bảng độ dài cung (arc-length lookup):** quãng đường mục tiêu tăng tuyến tính theo thời gian, $t$ được suy ra bằng cách tra ngược (inverse lookup) bảng độ dài cung; tốc độ xấp xỉ hằng số, với độ chính xác phụ thuộc vào sai số tích phân và sai số nội suy.

Trọng tâm số học là công thức cầu phương Gauss–Legendre (Gauss–Legendre quadrature), với nút và trọng số (nodes and weights) được tính bằng thuật toán Golub–Welsch, so sánh với công thức hình thang (trapezoidal rule) và công thức Simpson (Simpson's rule).

![Giao diện trên trình duyệt: đường cong chữ S tại τ = 0,7 s, chấm cam (tham số đều) đi trước chấm xanh (tra bảng độ dài cung); bên dưới là đồ thị tốc độ tức thời, bên phải là các điều khiển và kết quả](results/web.png)

## Cài đặt

Yêu cầu: Python ≥ 3.10, NumPy ≥ 1.24, SciPy ≥ 1.10, Matplotlib ≥ 3.7. Giao diện desktop cần môi trường đồ họa, giao diện trên trình duyệt cần một trình duyệt web; benchmark và chức năng xuất ảnh chạy được mà không cần màn hình.

```bash
python -m venv .venv
source .venv/bin/activate          # Windows PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install -e .
```

Quá trình cài đặt tạo thêm ba lệnh `bezier-lab`, `bezier-web` và `bezier-benchmark`. Nếu các lệnh này báo `No module named 'bezier_motion'` (gặp trên macOS với Python 3.14 khi hệ thống đánh dấu ẩn các tệp trong `.venv`), hãy dùng dạng `python -m ...` và chạy từ thư mục gốc của repo.

## Sử dụng giao diện

Dự án có hai giao diện dùng chung phần tính toán: giao diện trên trình duyệt và giao diện desktop Matplotlib. Cả hai khởi đầu với đường cong chữ S, Gauss 2 điểm, $m = 64$, $T = 5$ s.

### Giao diện trên trình duyệt

```bash
python -m bezier_motion.web                     # hoặc: bezier-web
python -m bezier_motion.web --port 8080         # chọn cổng khác
python -m bezier_motion.web --no-browser        # chỉ in địa chỉ, không tự mở trình duyệt
```

Lệnh này chạy một máy chủ cục bộ tại `127.0.0.1` (cổng 8000, hoặc một cổng trống nếu cổng này đang bận) rồi mở trang trong trình duyệt; dừng máy chủ bằng Ctrl+C. Mọi kết quả số vẫn do các module Python tính. Trang web chỉ vẽ, nhận thao tác và phát lại chuyển động đã được Python lấy mẫu tại 1001 thời điểm.

| Điều khiển | Tác dụng |
|---|---|
| Menu **Đường cong** và nút **Đặt lại** | Chọn một trong sáu đường cong mẫu, hoặc đưa các điểm về đường cong mẫu đang chọn. Bảng bên dưới hiển thị tọa độ hiện tại của `P0`…`P3`. |
| Kéo `P0`…`P3` | Thay đổi hình dạng; chuyển động dừng và trở về thời điểm 0. Đồ thị tốc độ và kết quả cập nhật ngay trong lúc kéo. Giữ <kbd>Shift</kbd> để điểm bám lưới. |
| Nút **Gauss 1**, **Gauss 2**, **Hình thang**, **Simpson** | Chọn công thức tích phân; dòng mô tả bên dưới cho biết bậc chính xác và số lần tính $g$. |
| Thanh trượt **m** và **T** | Số đoạn con, từ 4 đến 512; thời gian hoàn thành, từ 1 đến 20 s, bước 0,25 s. |
| **Chạy / Tạm dừng** (<kbd>Space</kbd>), **Về đầu** (<kbd>R</kbd>) | Như **Play / Pause** và **Restart** của giao diện desktop. |

Khung **Kết quả** hiển thị $L_\text{est}$, $v$, số lần tính $g$, $q$, cùng tham số $t$ tra được và quãng đường mục tiêu $s$ tại thời điểm hiện tại. Đồ thị tốc độ tức thời nằm ngay dưới hình, có vạch chỉ thời điểm hiện tại.

### Giao diện desktop (Matplotlib)

```bash
python -m bezier_motion                         # hoặc: bezier-lab
python -m bezier_motion --backend TkAgg         # chỉ định backend Matplotlib
python -m bezier_motion --snapshot preview.png  # lưu ảnh giao diện ban đầu rồi thoát
```

![Giao diện desktop Matplotlib: điểm điều khiển, hai điểm chuyển động, đồ thị tốc độ và các điều khiển số](results/gui.png)

| Điều khiển | Tác dụng |
|---|---|
| Kéo `P0`…`P3` (chuột trái) | Thay đổi hình dạng đường cong; chuyển động dừng và trở về thời điểm 0. Hình học cập nhật trong khi kéo; bảng độ dài cung và đồ thị tốc độ cập nhật khi thả chuột. |
| **Play / Pause** | Chạy, tạm dừng hoặc tiếp tục; chạy lại từ đầu nếu đã kết thúc. |
| **Restart** | Trở về thời điểm 0, giữ nguyên trạng thái chạy hoặc dừng. |
| **m panels** | Số đoạn con, từ 4 đến 512. |
| **T [s]** | Thời gian hoàn thành, từ 1 đến 20 s, bước 0,25 s. |
| Chọn công thức | Gauss 1, Gauss 2, Trapezoid (hình thang), Simpson. |

### Đặc điểm chung

Ở cả hai giao diện, khi thay đổi $m$, $T$ hoặc công thức, chương trình dựng lại bảng và đặt thời gian về 0. Thời gian mô phỏng được đọc từ đồng hồ đơn điệu (monotonic clock), không phụ thuộc số khung hình: giao diện desktop yêu cầu cập nhật mỗi 20 ms, giao diện trình duyệt cập nhật theo tần số làm tươi của màn hình, còn khoảng cách thực tế phụ thuộc tải hệ thống. Đồ thị tốc độ được tính bằng quy tắc đạo hàm hàm hợp (chain rule), không suy ra từ khoảng cách giữa các vị trí đã vẽ; tại các nút của bảng tra, chương trình dùng đạo hàm một phía (one-sided derivative).

## Cơ sở toán học

### Đường cong và độ dài cung

Với các điểm điều khiển (control points) $P_0, P_1, P_2, P_3 \in \mathbb{R}^2$:

$$
B(t)=(1-t)^3P_0+3(1-t)^2tP_1+3(1-t)t^2P_2+t^3P_3,\qquad t\in[0,1],
$$

$$
B'(t)=3(1-t)^2(P_1-P_0)+6(1-t)t(P_2-P_1)+3t^2(P_3-P_2).
$$

Hàm dưới dấu tích phân (integrand), độ dài cung tích lũy (cumulative arc length) và độ dài toàn phần lần lượt là

$$
g(t)=\lVert B'(t)\rVert_2,\qquad s(t)=\int_0^t g(u)\,du,\qquad L=s(1).
$$

Tham số $t$ không phải là thời gian. Vì $g(t)$ nói chung không phải hằng số, việc cho $t$ tăng đều không tạo ra tốc độ đều.

| Ký hiệu | Ý nghĩa |
|---|---|
| $t$ | Tham số đường cong, $t\in[0,1]$ |
| $\tau$ | Thời gian mô phỏng (s) |
| $m$ | Số đoạn con (panel) đều trên miền tham số |
| $q$ | Số nút Gauss trên mỗi đoạn con |
| $L_\text{est}$ | Độ dài toàn phần ước lượng bằng công thức đã chọn |
| $T$ | Thời gian hoàn thành chung của hai điểm |
| $v$ | Tốc độ mục tiêu, $v = L_\text{est}/T$ |

### Từ thời gian đến vị trí

Đoạn $[0,1]$ được chia thành $m$ đoạn con bằng nhau. Tích phân của $g$ trên từng đoạn con được cộng dồn thành bảng $(t_i, s_i)$, $i = 0,\dots,m$. Vì $s$ đơn điệu không giảm, ánh xạ ngược $s \mapsto t$ được xấp xỉ bằng nội suy tuyến tính (linear interpolation) trên bảng này. Với $\tau \ge 0$:

```text
f         = min(τ/T, 1)
t_uniform = f                           → điểm cam:       B(t_uniform)
s_target  = f · L_est = min(v·τ, L_est)
t_arc     = inverse_lookup(s_target)    → điểm xanh dương: B(t_arc)
```

Khi $L_\text{est} > 0$, cả hai điểm đến $P_3$ tại $\tau = T$. Lưu ý rằng $s_\text{target}$ là quãng đường *được ra lệnh*, chưa được kiểm chứng độc lập là quãng đường thực sự đã đi. Với đường cong suy biến (degenerate curve) có $L = 0$, cả hai điểm đứng yên và chương trình không phải tính $0/0$.

## Phương pháp số

### Các công thức cầu phương tổng hợp (composite quadrature rules)

Mọi công thức đều dùng phân hoạch đều (uniform partition); điểm mút chung của hai đoạn con kề nhau chỉ được tính một lần.

| Công thức | Điểm lấy mẫu trên mỗi đoạn con | Bậc chính xác đại số (degree of precision) | Số lần tính $g$ |
|---|---|---:|---:|
| Gauss 1 (công thức trung điểm, midpoint rule) | 1 nút trong | 1 | $m$ |
| Gauss 2 | 2 nút trong | 3 | $2m$ |
| Hình thang | 2 điểm mút | 1 | $m+1$ |
| Simpson | 2 điểm mút và trung điểm | 3 | $2m+1$ |

Công thức Simpson được áp dụng trên từng đoạn con với trung điểm của chính đoạn đó, nên $m$ không cần là số chẵn.

### Thuật toán Golub–Welsch

Nút và trọng số Gauss–Legendre $q$ điểm trên $[-1,1]$ được xác định từ ma trận Jacobi ba đường chéo đối xứng (symmetric tridiagonal Jacobi matrix), với đường chéo chính bằng 0 và các phần tử ngoài đường chéo

$$
\beta_k=\frac{k}{\sqrt{4k^2-1}},\qquad k=1,\ldots,q-1.
$$

Các trị riêng (eigenvalues) của ma trận là các nút $x_i$; nếu $V$ là ma trận các vectơ riêng (eigenvectors) chuẩn hóa thì trọng số là $w_i = 2V_{0i}^2$. Bài toán trị riêng được giải bằng `scipy.linalg.eigh_tridiagonal`; riêng trường hợp $q = 1$ được xử lý trực tiếp ($x_1 = 0$, $w_1 = 2$). Trên đoạn con $[a,b]$, mỗi nút được biến đổi thành $\tfrac{a+b}{2}+\tfrac{b-a}{2}x_i$ và mỗi trọng số được nhân với $\tfrac{b-a}{2}$. Ví dụ, với $q = 2$: $x_{1,2} = \pm 1/\sqrt{3}$ và $w_1 = w_2 = 1$.

Hàm `golub_welsch(q)` nhận mọi số nguyên dương $q$; giao diện và benchmark chỉ so sánh $q = 1$ và $q = 2$.

### Bậc chính xác và sai số

Công thức Gauss–Legendre $q$ điểm tích phân đúng mọi đa thức có bậc không vượt quá $2q-1$. Trên một đoạn con độ dài $h$, nếu $g$ đủ trơn thì phần dư (remainder) của công thức 1 điểm và 2 điểm là

$$
I-Q_1=\frac{h^3}{24}g''(\xi_1),\qquad
I-Q_2=\frac{h^5}{4320}g^{(4)}(\xi_2),
$$

với $\xi_1, \xi_2$ thuộc đoạn con đó. Do đó, sai số của công thức tổng hợp tương ứng là $O(m^{-2})$ và $O(m^{-4})$. Với các giả thiết độ trơn tương ứng, công thức hình thang có bậc 2 và công thức Simpson có bậc 4.

Cần lưu ý rằng $B'(t)$ là đa thức bậc hai, nhưng $g(t) = \lVert B'(t)\rVert$ nói chung là căn bậc hai của một đa thức bậc bốn, nên không thuộc lớp hàm được tích phân đúng. Tại các điểm dừng (stationary points), nơi $B'(t) = 0$, $g$ có thể mất tính trơn và các bậc hội tụ (order of convergence) nêu trên có thể không còn đạt được.

## Thực nghiệm (benchmark)

Benchmark chạy độc lập với giao diện và không cần màn hình. Để giữ nguyên kết quả có sẵn trong `results/`, hãy ghi ra một thư mục khác:

```bash
python -m bezier_motion.benchmark --output results_reproduced   # hoặc: bezier-benchmark ...
```

| Tùy chọn | Mặc định | Ý nghĩa |
|---|---|---|
| `--output` | `results` | Thư mục đầu ra; tự tạo nếu chưa có, tệp trùng tên sẽ bị ghi đè |
| `--m` | `4 8 16 32 64` | Các giá trị số đoạn con |
| `--samples` | `81` | Số thời điểm lấy mẫu, kể cả hai đầu mút (tối thiểu 3) |
| `--repeats` | `5` | Số lần lặp khi đo thời gian |
| `--duration` | `5` | Thời gian hoàn thành $T$ (s) |
| `--curves` | cả sáu | Chọn một hoặc nhiều đường cong mẫu |
| `--no-plots` | tắt | Chỉ xuất dữ liệu, không vẽ đồ thị |

Ví dụ: `python -m bezier_motion.benchmark --curves s_curve cusp --m 8 32 128 --no-plots --output results_small`.

### Các đường cong mẫu

| Tên | Mục đích |
|---|---|
| `uniform_line` | Đối chứng giải tích: $B(t) = (3t, 0)$, $s(t) = 3t$, $L = 3$ |
| `nonuniform_line` | Đoạn thẳng với tham số hóa không đều: $L = 3$, nhưng sai số nội suy ngược vẫn xuất hiện |
| `s_curve` | Đường cong phẳng tổng quát, tốc độ theo tham số biến thiên |
| `loop` | Đường cong khép kín: độ dài cung khác độ dời (displacement) |
| `cusp` | Bốn điểm thẳng hàng; đường cong đổi chiều và có điểm dừng; $L = 2\sqrt{3}/3$ |
| `stationary` | Bốn điểm trùng nhau; trường hợp suy biến $L = 0$ |

### Lời giải tham chiếu (reference solution)

Lời giải tham chiếu hoàn toàn độc lập với các công thức cầu phương và bảng tra của chương trình. Độ dài cung được tính bằng tích phân thích nghi (adaptive quadrature) `scipy.integrate.quad`, trong đó các điểm dừng được truyền vào làm điểm chia (breakpoints) và mọi cảnh báo tích phân được coi là lỗi. Tham số ngược được tìm bằng phương pháp Brent (`scipy.optimize.brentq`) với khoảng chứa nghiệm (bracket) $[0,1]$.

Mỗi đường cong được tính với hai mức dung sai (tolerance), $10^{-9}$ và $10^{-12}$. Tham chiếu được coi là ổn định nếu độ dài cung thay đổi không quá $5\cdot10^{-8}\max(1, L_\text{ref})$ và tham số ngược thay đổi không quá $5\cdot10^{-8}$ giữa hai mức. Nếu kiểm tra thất bại, chương trình vẫn ghi các tệp kết quả để người dùng xem xét rồi mới báo lỗi. Đây là kiểm tra tính ổn định số (numerical stability), không phải chứng nhận chặt chẽ về sai số.

### Đầu ra và các đại lượng đo

| Tệp | Nội dung |
|---|---|
| `summary.csv` | Mỗi dòng ứng với một cấu hình (đường cong, công thức, $m$): sai số, số lần tính $g$, độ đều của tốc độ, thời gian chạy |
| `motion.csv` | Giá trị tại từng thời điểm lấy mẫu: tham số, quãng đường mục tiêu và tham chiếu, các thành phần sai số có dấu |
| `metadata.json` | Phiên bản thư viện, nền tảng, thiết lập, điểm điều khiển, dung sai và kết quả kiểm tra tham chiếu |
| `<curve>.png` | Bốn đồ thị: sai số độ dài, sai số chuyển động và thời gian dựng bảng (theo số lần tính $g$); sai số chỉ do nội suy (theo $m$) |

Ký hiệu $f = \tau/T$, $s_\text{ref}$ là độ dài cung tham chiếu và $t_\text{arc}$ là tham số tra được từ bảng:

| Cột | Định nghĩa | Ý nghĩa |
|---|---|---|
| `length_abs_error` | $\lvert L_\text{est} - L_\text{ref}\rvert$ | Sai số độ dài toàn phần |
| `quadrature_table_max_error` | $\max_i \lvert s_i - s_\text{ref}(t_i)\rvert$ | Sai số tích phân tích lũy tại các nút của bảng |
| `inverse_residual_max` | $\max \lvert s_\text{ref}(t_\text{arc}) - s_\text{target}\rvert$ | Gồm sai số của bảng và sai số nội suy ngược |
| `interpolation_only_max_error` | $\max \lvert s_\text{ref}(\tilde t) - fL_\text{ref}\rvert$ | $\tilde t$ tra từ bảng dựng bằng $s_\text{ref}$ tại cùng các nút: tách riêng sai số nội suy |
| `target_bias_max` | $\max \lvert fL_\text{est} - fL_\text{ref}\rvert$ | Sai lệch mục tiêu do $L_\text{est}$ không chính xác |
| `motion_arc_max_error` | $\max \lvert s_\text{ref}(t_\text{arc}) - fL_\text{ref}\rvert$ | Sai số chuyển động tổng |
| `position_max_error` | $\max \lVert B(t_\text{arc}) - B(t_\text{ref})\rVert$ | Khoảng cách tới vị trí lý tưởng có tốc độ không đổi |
| `arc_speed_cv`, `uniform_t_speed_cv` | Hệ số biến thiên (coefficient of variation, CV) | Độ đều của tốc độ trung bình trên các khoảng thời gian; càng nhỏ càng đều |

Tại mỗi thời điểm, các sai số có dấu thỏa mãn `total_arc_error = inverse_residual + target_bias`; tuy nhiên giá trị lớn nhất của từng thành phần không nhất thiết cộng lại bằng giá trị lớn nhất của sai số tổng. CV được tính từ số gia độ dài cung tham chiếu chia cho $\Delta\tau$, không dùng độ dài dây cung (chord length) hay quãng đường được ra lệnh; với `stationary`, quy ước CV = 0.

### Đo thời gian

- `build_seconds_median` gồm: sinh nút và trọng số Gauss (nếu có), tính $g$, tích phân trên từng đoạn con và cộng dồn thành bảng.
- `lookup_batch_seconds_median` gồm việc ánh xạ toàn bộ lưới thời gian sang tham số; không gồm tính vị trí và vẽ.
- Giá trị báo cáo là trung vị qua các lần lặp, không có lượt chạy khởi động (warm-up). Lời giải tham chiếu, tính chỉ số, vẽ đồ thị và ghi tệp nằm ngoài phép đo.

Các đồ thị thang logarit dùng ngưỡng sàn $10^{-16}$; tệp CSV giữ nguyên giá trị gốc.

## Kết quả có sẵn

Thư mục `results/` chứa 120 cấu hình (6 đường cong × 4 công thức × 5 giá trị $m$) và 9720 mẫu thời gian (81 thời điểm trong 5 s cho mỗi cấu hình). Lời giải tham chiếu của cả sáu đường cong đều vượt qua kiểm tra ổn định.

Đường cong chữ S với $m = 64$:

| Công thức | Số lần tính $g$ | Sai số độ dài | Sai số chuyển động lớn nhất |
|---|---:|---:|---:|
| Gauss 1 | 64 | $9{,}33\cdot10^{-4}$ | $1{,}333\cdot10^{-3}$ |
| Gauss 2 | 128 | $7{,}71\cdot10^{-9}$ | $1{,}337\cdot10^{-3}$ |
| Hình thang | 65 | $1{,}87\cdot10^{-3}$ | $1{,}343\cdot10^{-3}$ |
| Simpson | 129 | $1{,}16\cdot10^{-8}$ | $1{,}337\cdot10^{-3}$ |

Nhận xét:

1. **Độ chính xác của tích phân không quyết định độ chính xác của chuyển động.** Gauss 2 giảm sai số độ dài khoảng $10^5$ lần so với Gauss 1, nhưng sai số chuyển động gần như không đổi. Ở $m = 64$, sai số chủ yếu đến từ nội suy tuyến tính của bảng tra ngược. Trên `nonuniform_line`, sai số chỉ do nội suy giảm khoảng 4 lần mỗi khi $m$ tăng gấp đôi, phù hợp với bậc $O(m^{-2})$ của nội suy tuyến tính.
2. **Chênh lệch nhỏ giữa các sai số chuyển động không đủ để xếp hạng các công thức,** vì một phần của chúng có thể do các thành phần sai số triệt tiêu lẫn nhau.
3. **Chuyển động tra bảng đều hơn rõ rệt:** CV tốc độ khoảng $0{,}0055$, so với $0{,}31$ của chuyển động tham số đều.

Các kết quả này thu được trên một đường cong với một giá trị $m$, nên không chứng minh rằng công thức Gauss luôn tốt hơn.

![Benchmark đường cong chữ S: sai số độ dài, sai số chuyển động, thời gian dựng bảng và sai số nội suy](results/s_curve.png)

Kết quả được tạo trên Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1, Linux x86_64. Hãy chạy lại benchmark để có số đo ứng với phiên bản mã và máy tính của bạn.

## Thực nghiệm cho báo cáo (mục III)

Ba thực nghiệm của mục III trong báo cáo được tạo bằng một lệnh, chạy dưới một giây:

```bash
python -m bezier_motion.experiments                                  # cả ba thực nghiệm
python -m bezier_motion.experiments tn2                              # chỉ một thực nghiệm
python -m bezier_motion.experiments --output ket_qua_thuc_nghiem.md  # ghi thêm ra tệp
```

| Thực nghiệm | Câu hỏi |
|---|---|
| TN1. Độ chính xác | Phương pháp nào chính xác hơn? Bậc hội tụ có đúng lý thuyết không? |
| TN2. Chi phí | Để đạt cùng ngưỡng sai số, Gauss tiết kiệm bao nhiêu lần tính hàm? |
| TN3. Cấu hình | Cùng ngân sách $N = q \times m$, nên tăng số nút Gauss hay số khoảng con? |

Kết quả được in thành bảng Markdown, sẵn để đưa vào báo cáo. Cách đọc kết quả, kết luận tương ứng và những điểm cần tránh khi viết được trình bày trong [THUC_NGHIEM.md](THUC_NGHIEM.md).

## Sử dụng như thư viện Python

Phần tính toán có thể dùng mà không cần mở giao diện. Ví dụ sau đồng thời là một phép kiểm tra giải tích:

```python
import numpy as np
from bezier_motion import CubicBezier, build_table, motion_parameters

curve = CubicBezier([[0, 0], [1, 0], [2, 0], [3, 0]])
table = build_table(curve, m=64, method="gauss", q=2)

tau = np.array([0.0, 2.5, 5.0])
t_uniform, t_arc, s_target = motion_parameters(table, tau, duration=5.0)
positions = curve.position(t_arc)

np.testing.assert_allclose(table.length, 3.0, rtol=0, atol=1e-12)
np.testing.assert_allclose(t_arc, [0.0, 0.5, 1.0], rtol=0, atol=1e-12)
np.testing.assert_allclose(positions[:, 0], s_target, rtol=0, atol=1e-12)
```

- `build_table(curve, m, method, q)`: `method` nhận `"gauss"`, `"trapezoid"` hoặc `"simpson"`; `q` chỉ dùng cho Gauss.
- `motion_parameters(table, tau, duration)` trả về `(t_uniform, t_arc, s_target)`.
- `table.inverse(distance)` nhận mảng và cắt giá trị về khoảng $[0, L_\text{est}]$.
- Ngoài ra còn có `golub_welsch(q)` và `motion_speeds(curve, table, tau, duration)`.

Dự án chưa có bộ kiểm thử tự động; việc kiểm chứng dựa trên ví dụ giải tích ở trên và benchmark so với lời giải tham chiếu.

## Cấu trúc mã nguồn

```text
bezier_motion/
├── __init__.py       # API tính toán công khai; không nhập giao diện
├── __main__.py       # Điểm vào cho python -m bezier_motion
├── curve.py          # Hình học Bézier bậc ba và các đường cong mẫu
├── quadrature.py     # Golub–Welsch, các công thức tổng hợp, đếm số lần tính g
├── motion.py         # Bảng độ dài cung, tra ngược, tham số chuyển động và tốc độ
├── reference.py      # Lời giải tham chiếu: tích phân thích nghi và tìm nghiệm
├── benchmark.py      # Đo đạc, tính chỉ số và xuất dữ liệu
├── experiments.py    # Ba thực nghiệm của mục III trong báo cáo
├── plotting.py       # Vẽ đồ thị benchmark (không cần màn hình)
├── playback.py       # Đồng hồ phát lại đơn điệu
├── rendering.py      # Vẽ bằng Matplotlib với kỹ thuật blitting
├── gui.py            # Giao diện desktop Matplotlib và các điều khiển
├── web.py            # Máy chủ cục bộ cho giao diện trình duyệt (chỉ dùng thư viện chuẩn)
└── static/
    └── index.html    # Trang web: vẽ, nhận thao tác và phát lại
results/              # Dữ liệu CSV, metadata, đồ thị và ảnh giao diện kèm theo
THUC_NGHIEM.md        # Hướng dẫn chạy và đọc kết quả thực nghiệm mục III
pyproject.toml        # Đóng gói, phụ thuộc và các lệnh CLI
```

Các module tính toán tách biệt với giao diện, phần vẽ và phần phát lại; benchmark gọi trực tiếp phần tính toán.

## Giới hạn

- Chỉ xử lý một đoạn Bézier bậc ba trong mặt phẳng; chưa hỗ trợ đường cong nhiều đoạn (multi-segment curves) hoặc không gian ba chiều.
- Tích phân dùng phân hoạch đều và bảng tra dùng nội suy tuyến tính. Công thức Clenshaw–Curtis (Clenshaw–Curtis quadrature) và phân hoạch thích nghi (adaptive partition) là hướng mở rộng; tích phân thích nghi hiện chỉ dùng cho lời giải tham chiếu.
- Tích phân chính xác không bảo đảm tốc độ đều. Khi bảng thưa hoặc đường cong có điểm dừng, tốc độ có thể dao động mạnh; với `cusp` và $m = 4$, chuyển động tra bảng còn kém đều hơn chuyển động tham số đều.
- Sai số lớn nhất được lấy trên lưới thời gian rời rạc, nên có thể bỏ sót cực trị nằm giữa các mẫu.
- Thời gian chạy phụ thuộc vào máy, phiên bản thư viện và tải hệ thống. Khoảng cách khung hình hiển thị trong giao diện desktop chỉ phản ánh nhịp cập nhật, không đo độ trễ hiển thị. Sáu đường cong mẫu không đại diện cho mọi cấu hình điểm điều khiển.

## Tài liệu tham khảo

1. Mark H. Holmes, *Introduction to Scientific Computing and Data Analysis*, Springer, 2016, Mục 6.4 *Methods Based on Precision*. [Trang nhà xuất bản](https://link.springer.com/book/10.1007/978-3-319-30256-0).
2. Tài liệu SciPy: [eigh_tridiagonal](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh_tridiagonal.html), [quad](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.quad.html), [brentq](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.brentq.html).
