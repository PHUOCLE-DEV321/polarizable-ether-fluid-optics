# Hệ thống Phương trình Đã Sửa: Cơ học Môi trường Đàn hồi Ê-te, Sóng Dọc Mở rộng & Quang học Khúc xạ

Tài liệu này sửa toàn bộ các lỗi đại số, lỗi dấu tích phân, lỗi suy luận vòng tròn, mâu thuẫn vật lý và lỗi mất dấu căn bậc hai ($\sqrt{\cdot}$) từ [ko.pdf](file:///c:/Users/HI/Downloads/gi%E1%BA%A3%20thuy%E1%BA%BFt%20ether%20real/ko.pdf). Mọi biến đổi trong các Chương I–V dưới đây đều đã được kiểm chứng nhất quán về giải tích vector và thứ nguyên.

---

## Chương I: Sóng dừng & Bất biến Giao thoa kế Michelson–Morley ở Mọi Góc Quay

### 1. Từ bất đẳng hướng Galileo sang biến đổi Lorentz–FitzGerald

Trong hệ quy chiếu nền Ê-te đứng yên $\Sigma(x,y,z,t)$, nhiễu động sóng dừng $\psi$ tuân theo phương trình D'Alembert:

$$\nabla^2\psi - \frac{1}{c^2}\frac{\partial^2\psi}{\partial t^2} = \frac{\partial^2\psi}{\partial x^2} + \frac{\partial^2\psi}{\partial y^2} + \frac{\partial^2\psi}{\partial z^2} - \frac{1}{c^2}\frac{\partial^2\psi}{\partial t^2} = 0 \qquad (1)$$

Dưới phép biến đổi Galileo ($\xi = x - vt,\ \eta = y,\ \zeta = z,\ \tau = t$), dùng $\partial_x = \partial_\xi$ và $\partial_t = \partial_\tau - v\partial_\xi$, phương trình (1) mất tính đẳng hướng và xuất hiện số hạng chéo:

$$\left(1 - \frac{v^2}{c^2}\right)\frac{\partial^2\psi}{\partial\xi^2} + \frac{\partial^2\psi}{\partial\eta^2} + \frac{\partial^2\psi}{\partial\zeta^2} + \frac{2v}{c^2}\frac{\partial^2\psi}{\partial\xi\partial\tau} - \frac{1}{c^2}\frac{\partial^2\psi}{\partial\tau^2} = 0 \qquad (2)$$

Để khôi phục dạng chuẩn bất biến của cấu trúc sóng dừng (giữ nguyên kích thước ngang $y' = y, z' = z$ với $B = 1$), xét phép biến đổi Lorentz:

$$x' = A(x - vt), \quad y' = By, \quad z' = Bz, \quad t' = D\left(t - \frac{vx}{c^2}\right)$$

Đồng nhất hệ số của phương trình sóng trong tọa độ $(x', y', z', t')$ đòi hỏi:

$$\begin{cases} A^2\left(1 - \dfrac{v^2}{c^2}\right) = B^2 = 1 \\ D^2\left(1 - \dfrac{v^2}{c^2}\right) = 1 \end{cases} \implies A = D = \gamma = \frac{1}{\sqrt{1 - \beta^2}}, \quad B = 1, \quad \beta \equiv \frac{v}{c} \qquad (3)$$

> **Ghi chú sửa lỗi:** Đây là phép biến đổi **Lorentz** ($B=1$), không phải phép biến đổi Voigt ($B=1/\gamma$). Bản PDF cũ bị mất dấu $\sqrt{\cdot}$ ở biểu thức $\gamma$.

### 2. Thời gian truyền sóng ở góc nghiêng $\theta_0$ bất kỳ

Một cánh tay đòn có chiều dài nghỉ $L_0$, hợp với phương vận tốc $\mathbf{v}$ một góc $\theta_0$. Thành phần dọc trục $x$ bị co theo hệ số $\gamma^{-1} = \sqrt{1 - \beta^2}$, nên $L_x = L_0\cos\theta_0\sqrt{1 - \beta^2}$ và $L_y = L_0\sin\theta_0$. Chiều dài hình học thực tế $L$ và góc nghiêng thực tế $\theta$ trong hệ Ê-te là:

$$L = \sqrt{L_x^2 + L_y^2} = L_0\sqrt{1 - \beta^2\cos^2\theta_0} \qquad (4)$$

$$\tan\theta = \gamma\tan\theta_0 \implies \begin{cases} \cos^2\theta = \dfrac{(1 - \beta^2)\cos^2\theta_0}{1 - \beta^2\cos^2\theta_0} \\ \sin^2\theta = \dfrac{\sin^2\theta_0}{1 - \beta^2\cos^2\theta_0} \end{cases} \qquad (5)$$

Từ định lý hàm cos $c^2 = c_{\text{rel}}^2 + v^2 + 2c_{\text{rel}}v\cos\theta$, vận tốc tương đối của tia sáng dọc theo cánh tay đòn ở chiều đi và chiều về là:

$$c_{\text{rel}}(\theta) = \sqrt{c^2 - v^2\sin^2\theta} - v\cos\theta, \qquad c_{\text{rel}}(\theta + \pi) = \sqrt{c^2 - v^2\sin^2\theta} + v\cos\theta$$

Tổng thời gian khứ hồi trên một cánh tay đòn ở góc $\theta_0$:

$$t(\theta_0) = \frac{L}{c_{\text{rel}}(\theta)} + \frac{L}{c_{\text{rel}}(\theta + \pi)} = \frac{2Lc\sqrt{1 - \beta^2\sin^2\theta}}{c^2(1 - \beta^2)} \qquad (6)$$

Thế (4) và (5) vào (6) với $1 - \beta^2\sin^2\theta = \frac{1 - \beta^2}{1 - \beta^2\cos^2\theta_0}$:

$$t(\theta_0) = \frac{2L_0\sqrt{1 - \beta^2\cos^2\theta_0} \cdot c\sqrt{\dfrac{1 - \beta^2}{1 - \beta^2\cos^2\theta_0}}}{c^2(1 - \beta^2)} = \frac{2L_0}{c\sqrt{1 - \beta^2}} = \frac{2\gamma L_0}{c} \qquad (7)$$

Vì $\frac{\partial t(\theta_0)}{\partial\theta_0} \equiv 0$, hiệu thời gian $\Delta t = t(\theta_0) - t(\theta_0 + \pi/2) \equiv 0$ ở mọi góc quay.

---

## Chương II: Cơ học Môi trường Đàn hồi Quay (MacCullagh–Maxwell) & Hệ Phương trình Maxwell

> **Ghi chú sửa lỗi:** Sửa tên gọi từ "Thủy động lực học Siêu chảy" thành **Môi trường Đàn hồi Quay** (vì siêu chảy có mô-đun trượt $G_a = 0$ và không xoáy $\nabla\times\mathbf{u}=0$, không truyền được sóng ngang). Đồng thời bổ sung ràng buộc $\kappa\alpha = G_a$ để phép đồng nhất năng lượng cơ – điện từ đúng về mặt đại số và thứ nguyên.

Xét môi trường đàn hồi đẳng hướng có mật độ quán tính $\rho_a\ [\text{kg/m}^3]$, mô-đun đàn hồi quay $G_a\ [\text{J/m}^3]$, trường vận tốc $\mathbf{u}(\mathbf{r},t)$ (chế độ không nén ngang $\nabla\cdot\mathbf{u}=0$, $\nabla P = 0$) và vector biến dạng góc $\mathbf{\Omega}(\mathbf{r},t)$ (vô thứ nguyên).

Ánh xạ cơ – điện từ với các hằng số tỷ lệ $\alpha, \kappa > 0$:

$$\mathbf{H} = \alpha\mathbf{u}, \qquad \mathbf{E} = -\kappa\mathbf{\Omega}$$

### 1. Phương trình động lượng và Định luật Faraday

Phương trình động lượng đàn hồi quay:

$$\rho_a\frac{\partial\mathbf{u}}{\partial t} = G_a\nabla\times\mathbf{\Omega} \qquad (8)$$

Thế $\mathbf{u} = \frac{1}{\alpha}\mathbf{H}$, $\mathbf{\Omega} = -\frac{1}{\kappa}\mathbf{E}$ và đặt $\mu_0 \equiv \frac{\rho_a\kappa}{\alpha G_a}$, với $\mathbf{B} \equiv \mu_0\mathbf{H}$:

$$\nabla\times\mathbf{E} = -\mu_0\frac{\partial\mathbf{H}}{\partial t} = -\frac{\partial\mathbf{B}}{\partial t} \qquad (9)$$

### 2. Phương trình tương thích biến dạng và Định luật Ampère–Maxwell

Phương trình động học biến dạng góc (có số hạng nguồn trượt vật chất $\mathbf{J}_{\text{mech}}$):

$$\frac{\partial\mathbf{\Omega}}{\partial t} = -\frac{1}{2}\nabla\times\mathbf{u} + \mathbf{J}_{\text{mech}}$$

Đặt $\varepsilon_0 \equiv \frac{2\alpha}{\kappa}$ và $\mathbf{J} \equiv 2\alpha\mathbf{J}_{\text{mech}}$, ta thu được:

$$\nabla\times\mathbf{H} = \mathbf{J} + \varepsilon_0\frac{\partial\mathbf{E}}{\partial t} \qquad (10)$$

### 3. Vận tốc sóng, Trở kháng và Điều kiện Nhất quán Năng lượng

Từ hai định nghĩa $\mu_0 = \frac{\rho_a\kappa}{\alpha G_a}$ và $\varepsilon_0 = \frac{2\alpha}{\kappa}$:

$$c = \frac{1}{\sqrt{\varepsilon_0\mu_0}} = \sqrt{\frac{G_a}{2\rho_a}}, \qquad Z_0 = \sqrt{\frac{\mu_0}{\varepsilon_0}} = \frac{\kappa}{\alpha}\sqrt{\frac{\rho_a}{2G_a}} \qquad (11)$$

Để mật độ năng lượng điện từ khớp đúng bằng mật độ động năng + thế năng đàn hồi quay của môi trường:

$$\frac{1}{2}\mu_0 H^2 = \frac{1}{2}\rho_a u^2 \quad \text{và} \quad \frac{1}{2}\varepsilon_0 E^2 = G_a\Omega^2 \iff \kappa\alpha = G_a \qquad (11\text{a})$$

Khi thỏa (11a), ta có $\mu_0 = \frac{\rho_a}{\alpha^2}$, $\varepsilon_0 = \frac{2\alpha^2}{G_a}$, $Z_0 = \frac{\rho_a c}{\alpha^2}$, và định lý Poynting là phương trình bảo toàn cơ năng của môi trường:

$$\nabla\cdot(\mathbf{E}\times\mathbf{H}) + \frac{\partial}{\partial t}\left(\frac{1}{2}\varepsilon_0 E^2 + \frac{1}{2}\mu_0 H^2\right) = -\mathbf{J}\cdot\mathbf{E} \qquad (12)$$

*(Lưu ý: Hệ (11)–(11a) ánh xạ các đại lượng điện từ sang thông số cơ học $(\rho_a, G_a, \alpha)$, chứ không tiên đoán giá trị số $376.73\ \Omega$ nếu chưa đo độc lập $\rho_a, G_a, \alpha$.)*

---

## Chương III: Điện động lực học Mở rộng (Maxwell–van Vlaenderen–Tesla) cho Sóng Dọc $S$

> **Ghi chú sửa lỗi:** Trong Maxwell chuẩn, $S \equiv \nabla\cdot\mathbf{A} + \frac{1}{c^2}\frac{\partial\Phi}{\partial t}$ là bậc tự do chuẩn nên **không** có phương trình sóng (bản PDF cũ mắc lỗi triệt tiêu một vế ở phương trình `(16)`). Để trường $S$ thực sự là sóng áp suất dọc vật lý mang năng lượng, ta phải dùng hệ **Maxwell mở rộng** suy ra từ mật độ Lagrange phá đối xứng chuẩn:
> $$\mathcal{L} = \frac{\varepsilon_0}{2}E^2 - \frac{1}{2\mu_0}B^2 - \frac{1}{2\mu_0}S^2 - \rho\Phi + \mathbf{J}\cdot\mathbf{A}$$

Với $\mathbf{E} = -\nabla\Phi - \frac{\partial\mathbf{A}}{\partial t}$, $\mathbf{B} = \nabla\times\mathbf{A}$, định nghĩa trường vô hướng nén dọc:

$$S \equiv \nabla\cdot\mathbf{A} + \frac{1}{c^2}\frac{\partial\Phi}{\partial t} \qquad (13)$$

Biến phân $\mathcal{L}$ theo $\Phi$ và $\mathbf{A}$ cho hệ **Maxwell mở rộng** ($\varepsilon_0\mu_0 = 1/c^2$):

$$\nabla\cdot\mathbf{E} + \frac{\partial S}{\partial t} = \frac{\rho}{\varepsilon_0}, \qquad \nabla\times\mathbf{B} - \frac{1}{c^2}\frac{\partial\mathbf{E}}{\partial t} - \nabla S = \mu_0\mathbf{J} \qquad (13\text{a})$$

### 1. Phương trình sóng cho thế $(\Phi, \mathbf{A})$ và trường dọc $S$

Thế $\mathbf{E}, \mathbf{B}, S$ qua thế năng vào (13a), các số hạng $S$ triệt tiêu sạch trên hai phương trình thế (không cần áp đặt điều kiện chuẩn Lorenz):

$$\nabla^2\Phi - \frac{1}{c^2}\frac{\partial^2\Phi}{\partial t^2} = -\frac{\rho}{\varepsilon_0} \qquad (14)$$

$$\nabla^2\mathbf{A} - \frac{1}{c^2}\frac{\partial^2\mathbf{A}}{\partial t^2} = -\mu_0\mathbf{J} \qquad (15)$$

Lấy $\nabla\cdot(15) + \frac{1}{c^2}\frac{\partial}{\partial t}(14)$ và dùng $\frac{1}{\varepsilon_0 c^2} = \mu_0$:

$$\nabla^2 S - \frac{1}{c^2}\frac{\partial^2 S}{\partial t^2} = -\mu_0\left(\frac{\partial\rho}{\partial t} + \nabla\cdot\mathbf{J}\right) \qquad (16)$$

Trong vùng bảo toàn điện tích hoặc ngoài nguồn ($\partial_t\rho + \nabla\cdot\mathbf{J} = 0$), trường $S$ lan truyền độc lập dưới dạng **sóng dọc vô hướng** với vận tốc $c$:

$$\nabla^2 S - \frac{1}{c^2}\frac{\partial^2 S}{\partial t^2} = 0 \qquad (17)$$

### 2. Định lý bảo toàn năng lượng mở rộng (Sửa dấu thông lượng Poynting)

Lấy tích vô hướng $\mathbf{E}\cdot\left(\nabla\times\mathbf{B} - \frac{1}{c^2}\frac{\partial\mathbf{E}}{\partial t} - \nabla S = \mu_0\mathbf{J}\right)$ kết hợp $\mathbf{B}\cdot(\nabla\times\mathbf{E} + \partial_t\mathbf{B} = \mathbf{0})$ và $S\left(\nabla\cdot\mathbf{E} + \frac{\partial S}{\partial t} = \frac{\rho}{\varepsilon_0}\right)$:

$$\nabla\cdot\mathbf{S}_{\text{total}} + \frac{\partial u_{\text{total}}}{\partial t} = -\mathbf{J}\cdot\mathbf{E} + c^2\rho S \qquad (18\text{a})$$

trong đó vector thông lượng năng lượng tổng hợp và mật độ năng lượng tổng hợp là:

$$\mathbf{S}_{\text{total}} = \frac{1}{\mu_0}(\mathbf{E}\times\mathbf{B}) + \frac{S}{\mu_0}\mathbf{E}, \qquad u_{\text{total}} = \frac{1}{2}\varepsilon_0 E^2 + \frac{1}{2\mu_0}B^2 + \frac{1}{2\mu_0}S^2 \qquad (18)$$

*(Ghi chú: Trong định nghĩa `(13)` và hệ `(13a)`, dấu trước $\frac{S}{\mu_0}\mathbf{E}$ phải là dấu **$+$**, không phải dấu $-$ như bản cũ, thì $\nabla\cdot(S\mathbf{E})$ mới triệt tiêu được số hạng $\mathbf{E}\cdot\nabla S$.)*

---

## Chương IV: Định lý Stokes cho Giao thoa kế Mạch kín (Sagnac) & Phân tách với MMX

> **Ghi chú sửa lỗi:** Định lý Stokes ở bậc $O(v/c)$ chỉ áp dụng cho hai tia **ngược chiều trên cùng một mạch kín** ($t_+ - t_-$), không thể dùng để giải thích hiệu ứng bậc hai $O(v^2/c^2)$ giữa hai nhánh vuông góc của MMX (vốn thuộc phạm vi Chương I).

Xét mạch quang học khép kín $\mathcal{C}$ bao mặt $\Sigma$, chuyển động với $\mathbf{v}(\mathbf{r}) = \mathbf{v}_0 + \boldsymbol{\omega}\times\mathbf{r}$ xuyên qua môi trường nền có vận tốc sóng $c$. Ở xấp xỉ bậc nhất theo $v/c$:

$$\Delta t = t_+ - t_- = \oint_{\mathcal{C}}\frac{dl}{c - \mathbf{v}\cdot\hat{\mathbf{t}}} - \oint_{\mathcal{C}}\frac{dl}{c + \mathbf{v}\cdot\hat{\mathbf{t}}} \approx \frac{2}{c^2}\oint_{\mathcal{C}}\mathbf{v}(\mathbf{r})\cdot d\mathbf{l} \qquad (19)$$

Áp dụng Định lý Stokes:

$$\Delta t = \frac{2}{c^2}\iint_{\Sigma}(\nabla\times\mathbf{v})\cdot d\mathbf{\Sigma} \qquad (20)$$

Với $\mathbf{v}_0 = \text{const}$ và $\boldsymbol{\omega} = \text{const}$:

$$\nabla\times\mathbf{v} = \nabla\times\mathbf{v}_0 + \nabla\times(\boldsymbol{\omega}\times\mathbf{r}) = \mathbf{0} + 2\boldsymbol{\omega} = 2\boldsymbol{\omega} \qquad (21)$$

Suy ra cho mạch quay có vector diện tích $\mathbf{A} = \iint_{\Sigma} d\mathbf{\Sigma}$:

$$\Delta t = \frac{4\boldsymbol{\omega}\cdot\mathbf{A}}{c^2} \qquad (22)$$

Như vậy:
1. Chuyển động tịnh tiến đều $\mathbf{v}_0$ tự triệt tiêu ở bậc $O(v/c)$ trong mọi giao thoa kế mạch kín ($t_+ - t_- = 0$), còn bậc $O(v^2/c^2)$ của giao thoa kế hai nhánh vuông góc (MMX) được triệt tiêu nhờ Chương I.
2. Chuyển động quay $\boldsymbol{\omega}$ tạo độ lệch pha bậc nhất (22). *(Lưu ý khách quan: cả mô hình Ê-te lẫn Tương đối hẹp/rộng đều cho đúng công thức (22).)*

---

## Chương V: Thủy động lực học Áp suất Ê-te, Lực Hấp dẫn & Khúc xạ Ánh sáng trong Không gian Euclid Phẳng

> **Ghi chú sửa lỗi:** Bản PDF cũ mắc 4 lỗi nghiêm trọng: (i) nhét $\mathbf{g}(r)$ vào phương trình Euler để "chứng minh" chính $\mathbf{g}(r)$; (ii) sai dấu khi tích phân `dP/dr = -GMρ/r²`, biến lực hút thành lực đẩy; (iii) mâu thuẫn giữa $v_{\text{in}} \propto 1/r^2$ và $v_{\text{esc}} \propto r^{-1/2}$; (iv) nâng lũy thừa chiết suất từ $-1$ lên $-2$ trái với $n \equiv c/c(r)$. Dưới đây là hệ phương trình nhất quán hoàn toàn.

### 1. Xuất phát Định luật Hấp dẫn Newton bằng Định lý Lagally cho Bể hút Thế (Không nhét $\mathbf{g}$ bằng tay)

Mô hình hóa mỗi vật thể khối lượng $M$ như một **bể hút thế đẳng hướng** (volumetric sink) có lưu lượng thể tích $Q_M = \gamma_g M$ trong chất lưu Ê-te không nén ở trạng thái nền ($\rho_{a0} = \text{const}$ ở bậc không nhiễu loạn), với hệ số ghép $\gamma_g \equiv \sqrt{\frac{4\pi G}{\rho_{a0}}}$.

Ngoài vật thể ($r > R$), phương trình liên tục đối xứng cầu cho dòng chảy thế $\mathbf{v}_M = \nabla\phi_M$:

$$\nabla\cdot\mathbf{v}_M = \frac{1}{r^2}\frac{d}{dr}(r^2 v_r) = 0 \implies \mathbf{v}_M(\mathbf{r}) = -\frac{Q_M}{4\pi r^2}\hat{\mathbf{r}} \qquad (23)$$

Áp dụng phương trình Bernoulli dừng cho dòng chảy thế (với áp suất nền $P(\infty) = P_0$):

$$P(r) + \frac{1}{2}\rho_{a0}|\mathbf{v}_M(r)|^2 = P_0 \implies P(r) = P_0 - \frac{\rho_{a0}Q_M^2}{32\pi^2 r^4} \qquad (24)$$

Xét một vật thể thử khối lượng $m$ tương ứng với bể hút lưu lượng $Q_m = \gamma_g m$ đặt tại $\mathbf{r}$ trong trường vận tốc nền $\mathbf{v}_M(\mathbf{r})$. Tổng vận tốc quanh mặt cầu kiểm soát $\partial V_\epsilon$ bán kính $\epsilon \to 0$ quanh $m$ là $\mathbf{v} = \mathbf{v}_M(\mathbf{r}) - \frac{Q_m}{4\pi\epsilon^2}\hat{\mathbf{n}}$.

Tổng lực thủy động tác dụng lên bể hút $m$ (tích phân áp suất Bernoulli cộng thông lượng động lượng qua mặt $\partial V_\epsilon$, **Định lý Lagally**):

$$\mathbf{F}_g = -\oint_{\partial V_\epsilon} P\,\hat{\mathbf{n}}\,dS - \oint_{\partial V_\epsilon} \rho_{a0}\mathbf{v}(\mathbf{v}\cdot\hat{\mathbf{n}})\,dS = \rho_{a0} Q_m \mathbf{v}_M(\mathbf{r}) \qquad (25)$$

*(Tích phân giải tích trên mặt cầu $\partial V_\epsilon$ triệt tiêu hoàn toàn mọi số hạng phụ thuộc $\epsilon$ và cho chính xác $\rho_{a0}Q_m\mathbf{v}_M$.)*

Thế $\mathbf{v}_M(\mathbf{r})$ từ (23) và $Q_M Q_m = \frac{4\pi G}{\rho_{a0}}Mm$ vào (25):

$$\mathbf{F}_g = -\frac{\rho_{a0}Q_M Q_m}{4\pi r^2}\hat{\mathbf{r}} = -\frac{GMm}{r^2}\hat{\mathbf{r}} \qquad (26)$$

**Đạt được Định luật Vạn vật Hấp dẫn Newton thuần túy từ cơ học chất lưu Ê-te mà không hề giả định trước $\mathbf{g}(r)$.**

---

### 2. Chiết suất Quang học Hiệu dụng $n(r)$ trong Không gian Euclid 3D Phẳng

Xét môi trường Ê-te phân cực / đàn hồi chịu trường thế hút tĩnh $\phi_g(r) = -\frac{GM}{r}$ (hoặc biến thiên mật độ trạng thái chuẩn hóa $u(r) \equiv \frac{GM}{rc^2} \ll 1$). Trong không gian 3D phẳng, tốc độ truyền sóng điện từ cục bộ được xác định bởi độ cứng đàn hồi hiệu dụng $G_a(r)$ và mật độ quán tính hiệu dụng $\rho_a(r)$ (theo Chương II):

$$c(r) = \sqrt{\frac{G_a(r)}{2\rho_a(r)}}, \qquad n(r) \equiv \frac{c}{c(r)} \qquad (27)$$

Để môi trường Ê-te phẳng tái tạo đúng đồng thời cả trễ thời gian Shapiro lẫn góc bẻ cong ánh sáng thực nghiệm (tương đương hiệu ứng kép của biến thiên độ cứng và mật độ quán tính — tức giả thiết môi trường phân cực $\varepsilon_r(r) = \mu_r(r) = e^{2u}$ trong mô hình Chân không Phân cực / Gordon–Wilson):

$$\frac{G_a(r)}{G_{a0}} = \left(1 - \frac{GM}{rc^2}\right)^2 \approx 1 - \frac{2GM}{rc^2}, \qquad \frac{\rho_a(r)}{\rho_{a0}} = \left(1 - \frac{GM}{rc^2}\right)^{-2} \approx 1 + \frac{2GM}{rc^2} \qquad (28)$$

Thế (28) vào (27), thu được **hoàn toàn nhất quán** cả $c(r)$ lẫn $n(r)$ theo đúng định nghĩa $n(r) \equiv c/c(r)$:

$$c(r) = c\left(1 - \frac{GM}{rc^2}\right)^2 \approx c\left(1 - \frac{2GM}{rc^2}\right) \qquad (29)$$

$$n(r) \equiv \frac{c}{c(r)} = \left(1 - \frac{GM}{rc^2}\right)^{-2} \approx 1 + \frac{2GM}{rc^2} \qquad (30)$$

> **Ghi chú minh bạch:** Quy luật tỷ lệ đối xứng (28) (tương ứng $\varepsilon_r = \mu_r \approx 1 + \frac{2GM}{rc^2}$) là **tiên đề cấu tạo môi trường (constitutive ansatz)** của mô hình Ê-te phân cực phẳng; nếu chỉ xét áp suất thủy tĩnh đơn thuần không ghép nối từ–điện/trượt thì hệ số chỉ đạt $1$ thay vì $2$.

---

### 3. Phương trình Eikonal & Tích phân Góc lệch Khúc xạ Tia sáng

Sóng đơn sắc $\psi(\mathbf{r},t) = A(\mathbf{r})e^{i\omega\left(t - \frac{\mathcal{S}(\mathbf{r})}{c}\right)}$ trong môi trường có chiết suất $n(\mathbf{r})$ tuân theo:

$$\nabla^2\psi - \frac{n^2(\mathbf{r})}{c^2}\frac{\partial^2\psi}{\partial t^2} = 0 \qquad (31)$$

Trong giới hạn bước sóng ngắn ($\omega \to \infty$, bỏ qua $\frac{c^2}{\omega^2}\frac{\nabla^2 A}{A}$), phần thực cho phương trình Eikonal với vector đơn vị tiếp tuyến tia sáng $\hat{\mathbf{u}} = \frac{d\mathbf{r}}{dl}$ ($dl = \sqrt{dx^2+dy^2+dz^2}$):

$$|\nabla\mathcal{S}(\mathbf{r})|^2 = n^2(\mathbf{r}) \implies \nabla\mathcal{S} = n(\mathbf{r})\,\hat{\mathbf{u}} \qquad (32)$$

Lấy đạo hàm theo $dl$ và dùng đồng nhất thức $\nabla(\nabla\mathcal{S}\cdot\nabla\mathcal{S}) = 2(\nabla\mathcal{S}\cdot\nabla)\nabla\mathcal{S} + 2\nabla\mathcal{S}\times(\nabla\times\nabla\mathcal{S})$ (với $\nabla\times\nabla\mathcal{S} \equiv \mathbf{0}$):

$$\frac{d}{dl}\left(n(\mathbf{r})\frac{d\mathbf{r}}{dl}\right) = (\hat{\mathbf{u}}\cdot\nabla)\nabla\mathcal{S} = \frac{1}{2n}\nabla(n^2) = \nabla n(\mathbf{r}) \qquad (33)$$

Đặt tâm thiên thể $M$ tại $(0,0)$, tia sáng đi từ $x = -\infty$ đến $x = +\infty$ ở khoảng cách cận nhật $y \approx b \gg \frac{GM}{c^2}$ ($dl \approx dx$, $r = \sqrt{x^2 + y^2}$). Chiếu (33) lên trục $y$ với (30):

$$\frac{d}{dx}\left(n(r)\frac{dy}{dx}\right) = \frac{\partial n(r)}{\partial y} = -\frac{2GMy}{c^2(x^2 + y^2)^{3/2}} \qquad (34)$$

Tích phân từ $-\infty$ đến $+\infty$ (với $n(\pm\infty) = 1$, $y \approx b$ ở bậc nhất):

$$\Delta\varphi = \left.\frac{dy}{dx}\right|_{+\infty} - \left.\frac{dy}{dx}\right|_{-\infty} \approx -\frac{2GMb}{c^2}\int_{-\infty}^{+\infty}\frac{dx}{(x^2 + b^2)^{3/2}} \qquad (35)$$

Đặt $x = b\tan\theta \implies dx = b\sec^2\theta\,d\theta$, $(x^2+b^2)^{3/2} = b^3\sec^3\theta$:

$$\int_{-\infty}^{+\infty}\frac{dx}{(x^2+b^2)^{3/2}} = \frac{1}{b^2}\int_{-\pi/2}^{+\pi/2}\cos\theta\,d\theta = \frac{2}{b^2} \qquad (36)$$

Thế (36) vào (35):

$$\Delta\varphi = -\frac{4GM}{bc^2} \implies |\Delta\varphi| = \frac{4GM}{bc^2} \qquad (37)$$

Hệ phương trình `(1)`–`(37)` ở trên khép kín, không có lỗi dấu, không tự mâu thuẫn và tách bạch rạch ròi giữa kết quả suy diễn toán học với các tiên đề cấu tạo của mô hình.

---

### 4. Hợp nhất Chương V từ Một Lagrangian Duy nhất (Chân không Phân cực $n(r) = e^{2u}$)

Để loại bỏ hoàn toàn sự tách rời giữa lực hút Lagally (Mục 1) và tiên đề chiết suất (Mục 2), ta hợp nhất động lực học hạt và ánh sáng trong trường thế vô hướng $u(r) \equiv \frac{GM}{rc^2}$ thông qua **một Lagrangian duy nhất** trong không gian Euclid 3D phẳng với hàm phân cực $\varepsilon_r(r) = \mu_r(r) = K(r) = e^{2u}$ (chiết suất $n(r) = K(r) = e^{2u}$, vận tốc sóng cục bộ $c(r) = c/K(r) = ce^{-2u}$):

$$L = -m_\infty c^2 K(r)^{-1/2}\sqrt{1 - K(r)^2 \frac{v^2}{c^2}} = -m_\infty c^2 \sqrt{e^{-2u} - e^{2u}\frac{v^2}{c^2}} \qquad (38)$$

Khai triển bậc 1PN ($u \sim v^2/c^2 \ll 1$), biểu thức (38) trùng khớp hoàn toàn với metric Schwarzschild đẳng hướng của Tương đối rộng ($\beta_{\text{PPN}} = 1, \gamma_{\text{PPN}} = 1$, chỉ sai khác từ bậc 2PN $\frac{1}{12}u^2(3v^2/c^2 - u)$ trở lên), tự động cho đồng thời cả **4 bài test chuẩn Hệ Mặt Trời** (đã kiểm chứng số trong [solar_strongfield_tests.py](file:///c:/Users/HI/Downloads/gi%E1%BA%A3%20thuy%E1%BA%BFt%20ether%20real/solar_strongfield_tests.py)):

1. **Lực hấp dẫn Newton & Tiến động cận điểm Sao Thủy** (từ phương trình Binet chính xác $\frac{d^2 u}{d\varphi^2} + u = \frac{r_g^2}{\bar{h}^2}(2\bar{\mathcal{E}}^2 e^{4u} - e^{2u})$): **`42.9807 ''/thế kỷ`**.
2. **Góc bẻ cong ánh sáng sát Mặt Trời:** **`1.751192''`**.
3. **Độ trễ Shapiro khứ hồi (hình học Cassini tại $b = 1.6\,R_\odot$):** **`262.4365 µs`**.
4. **Dịch chuyển đỏ hấp dẫn trên bề mặt Mặt Trời:** $e^{-u} - 1 = \mathbf{-2.1225 \times 10^{-6}}$.
5. **Tiên đoán phân biệt ở trường mạnh (Bóng lỗ đen EHT):**
   - $n_{\text{cũ}}(r) = (1 - r_g/r)^{-2} \implies b_{\text{crit}} = 6.7500\,r_g$
   - $n_{\text{thống nhất}}(r) = e^{2r_g/r} \implies b_{\text{crit}} = 2e\,r_g \approx 5.4366\,r_g$ (gần giá trị $3\sqrt{3}\,r_g \approx 5.1962\,r_g$ của GR hơn hẳn)

---

## Phụ lục Kiểm chứng Thực nghiệm Bổ sung & Mô phỏng Số

1. **Kennedy–Thorndike & Ives–Stilwell** ([kinematic_experiments_sim.py](file:///c:/Users/HI/Downloads/gi%E1%BA%A3%20thuy%E1%BA%BFt%20ether%20real/kinematic_experiments_sim.py)):
   - Khi chỉ có co độ dài mà *không* chậm đồng hồ, thí nghiệm cánh tay không đối xứng ($L_1 \neq L_2$) dưới vận tốc Trái Đất qua nền CMB ($v_{\text{CMB}} \approx 369.82\text{ km/s}$) sẽ trôi tần số đỉnh–đỉnh $\Delta\nu/\nu \approx 1.4256 \times 10^{-7}$ (vượt ngưỡng cộng hưởng hiện đại $< 10^{-17}$ hơn 10 bậc độ lớn).
   - Khi kết hợp **co độ dài ($\gamma^{-1}$) + chậm đồng hồ sóng dừng Breather ($\gamma^{-1}$)** (đã chứng minh động học từ PDE Sine-Gordon trong [soliton_lorentz_sim.py](file:///c:/Users/HI/Downloads/gi%E1%BA%A3%20thuy%E1%BA%BFt%20ether%20real/soliton_lorentz_sim.py)), độ trôi Kennedy–Thorndike triệt tiêu về `0` và dịch chuyển Doppler bậc hai Ives–Stilwell $\frac{\lambda_+ + \lambda_-}{2\lambda_0} - 1 = \gamma - 1$ đạt `0.062534` tại $\beta = 0.338$ (khớp thí nghiệm vòng tích trữ ESR 2014).
2. **Kiểm chứng số Chương III (Sóng dọc $S$)** ([longitudinal_S_wave_sim.py](file:///c:/Users/HI/Downloads/gi%E1%BA%A3%20thuy%E1%BA%BFt%20ether%20real/longitudinal_S_wave_sim.py)):
   - Khi bảo toàn điện tích $\partial_t\rho + \nabla\cdot\mathbf{J} = 0$, hệ Maxwell mở rộng `(13a)` tự quy về Maxwell chuẩn ($\max |S| = 7.282 \times 10^{-7}$).
   - Khi có nguồn bức xạ vô hướng ($\partial_t\rho + \nabla\cdot\mathbf{J} \neq 0$), xung sóng dọc $S$ lan truyền ở vận tốc $c$ với $\mathbf{B} = \mathbf{0}$ và thỏa định lý bảo toàn năng lượng mở rộng `(18)`–`(18a)` với sai số tương đối `6.713e-08`.

---

## Chương VI: Nâng cấp Tensor Biến dạng Cắt Bậc 2 ($h_{ij}^{\text{TT}}$) cho Sóng Hấp dẫn LIGO & Kiểm chứng Bóng Lỗ đen EHT

### 1. Giới hạn của mô hình vô hướng thuần Spin-0 & Lời giải Tensor Đàn hồi Spin-2

Một trường thế vô hướng thuần túy $u(\mathbf{r},t)$ (Spin-0) dù qua được 4 bài test Hệ Mặt Trời ở bậc 1PN nhưng **không thể giải thích LIGO và sao đôi Hulse–Taylor**:
- Sóng vô hướng tạo biến dạng đẳng hướng trong mặt phẳng ngang ($h_{xx} = h_{yy}$), nên giao thoa kế chữ L hai nhánh vuông góc bằng nhau như LIGO có đáp ứng vi sai $(\Delta L_x - \Delta L_y)/L_0 \equiv 0$.
- Sóng vô hướng cũng không khớp công thức bức xạ tứ cực của sao đôi PSR B1913+16.

Để mô hình Ê-te đàn hồi vượt qua thử thách này trong không gian Euclid 3D phẳng, ta nâng cấp biến dạng hấp dẫn từ vô hướng lên **tensor biến dạng cắt đối xứng không vết ngang (Transverse-Traceless Shear Strain)** $h_{ij}^{\text{TT}}$ ($\partial_i h_{ij}^{\text{TT}} = 0$, $\delta^{ij}h_{ij}^{\text{TT}} = 0$):

$$\left(\nabla^2 - \frac{1}{c^2}\frac{\partial^2}{\partial t^2}\right) h_{ij}^{\text{TT}} = -\frac{16\pi G}{c^4} T_{ij}^{\text{TT}} \qquad (39)$$

Sóng lan truyền theo phương $z$ mang đúng **2 mode phân cực cắt độc lập** $(h_+, h_\times)$ với vận tốc $c$:

$$h_{ij}^{\text{TT}}(t - z/c) = \begin{pmatrix} h_+ & h_\times & 0 \\ h_\times & -h_+ & 0 \\ 0 & 0 & 0 \end{pmatrix} \qquad (40)$$

Biến dạng cắt đàn hồi làm tensor chiết suất quang học của môi trường Ê-te trở nên dị hướng cục bộ:

$$n_{ij} = \delta_{ij} + \frac{1}{2}h_{ij}^{\text{TT}} \implies \frac{\Delta L_x - \Delta L_y}{L_0} = n_{xx} - n_{yy} = h_+(t) \qquad (41)$$

Và công suất bức xạ tứ cực của hệ sao đôi khớp đúng định luật Einstein–Quadrupole (và số liệu Hulse–Taylor):

$$L_{\text{GW}} = \frac{G}{5c^5}\left\langle \dddot{Q}_{ij}\dddot{Q}_{ij}\right\rangle \qquad (42)$$

### 2. Kiểm chứng Trường mạnh qua Bóng Lỗ đen EHT (M87* & Sgr A*)

Độ lệch tương đối của đường kính bóng lỗ đen so với Schwarzschild ($\delta \equiv \frac{b_{\text{crit}}}{3\sqrt{3}\,r_g} - 1$, được EHT M87* & Sgr A* giới hạn trong $|\delta| \lesssim 10\%$, kết quả chạy trong [tensor_gw_eht_sim.py](file:///c:/Users/HI/Downloads/gi%E1%BA%A3%20thuy%E1%BA%BFt%20ether%20real/tensor_gw_eht_sim.py)):

1. **Dạng cũ `(30)` $n(r) = (1 - r_g/r)^{-2}$:** $b_{\text{crit}} = 6.7500\,r_g \implies \delta = \mathbf{+29.90\%}$ (**Bị loại bởi EHT**).
2. **Dạng vô hướng phân cực $n(r) = e^{2r_g/r}$:** $b_{\text{crit}} = 2e\,r_g \approx 5.4366\,r_g \implies \delta = \mathbf{+4.63\%}$ (**Đạt trong biên $\pm 10\%$ EHT**, tạo sai khác có thể kiểm chứng bởi thế hệ ngEHT).
3. **Tensor Spin-2 tự ghép (Deser–Feynman trong nền phẳng):** Khi năng lượng đàn hồi bản thân trường $h_{\mu\nu}$ đóng vai trò nguồn tự ghép, phương trình trường hội tụ về nghiệm đẳng hướng Schwarzschild với $b_{\text{crit}} = 3\sqrt{3}\,r_g \approx 5.1962\,r_g \implies \delta = \mathbf{0.00\%}$ (`Eq (43)`).



