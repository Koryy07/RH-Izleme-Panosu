# RH İzleme Panosu
### Riemann Hipotezi İçin Sayısal Tutarlılık Analiz Aracı

**RH İzleme Panosu**, Riemann Hipotezi'nin (RH) belirli bir sayısal sonucunu incelemek amacıyla geliştirilmiş, von Mangoldt fonksiyonuna dayalı bir hesaplama ve görselleştirme aracıdır.

Araç, asal sayıların dağılımını tanımlayan aritmetik ifadeler ile Riemann zeta fonksiyonunun trivial olmayan sıfırlarını içeren açık formül yaklaşımını karşılaştırır. Temel amacı, seçilen \(X\) değerleri boyunca ilgili hata teriminin davranışını ve RH altında beklenen sayısal sınırla ilişkisini gözlemlemektir.

> **Matematiksel kapsam ve sınırlama**
>
> Bu yazılım Riemann Hipotezi'nin ispatı değildir ve RH'nin doğruluğunu kesin olarak belirleyemez. Yalnızca belirli bir matematiksel ifadenin sayısal davranışını inceler.
>
> Sonlu sayıda sıfır kullanılarak elde edilen sonuçlar, açık formülün kesilmiş sayısal yaklaşımlarıdır. Dolayısıyla gözlemlenen uyum, matematiksel bir ispat veya evrensel doğrulama olarak yorumlanmamalıdır.

---

## 1. Matematiksel Amaç

Araçta incelenen temel büyüklük aşağıdaki şekilde tanımlanır:

\[
E(X)=
\sum_{n\leq X}\Lambda(n)
\left(\frac{X}{n}-1\right)
-X\log X+(1+\gamma)X
\]

Burada:

- \(X\): İncelenen pozitif reel parametre.
- \(\Lambda(n)\): von Mangoldt fonksiyonu.
- \(\gamma\): Euler–Mascheroni sabiti.

von Mangoldt fonksiyonu:

\[
\Lambda(n)=
\begin{cases}
\log p, & n=p^k,\quad k\geq 1\\
0, & \text{diğer durumlarda}
\end{cases}
\]

şeklinde tanımlanır.

Riemann zeta fonksiyonunun trivial olmayan sıfırlarının tamamı kritik şerit içerisinde yer alır:

\[
0<\operatorname{Re}(s)<1
\]

Riemann Hipotezi, bu sıfırların tamamının kritik doğru üzerinde bulunduğunu ileri sürer:

\[
\operatorname{Re}(s)=\frac12
\]

Bu araç, söz konusu hipotezin öngördüğü hata terimi davranışını sayısal olarak incelemeye odaklanır.

## 2. İncelenen Sayısal Sınır

RH altında, uygun açık formül yorumuyla ve belirtilen hata terimleri dikkate alınarak incelenen normalize edilmiş büyüklük için şu sınır kullanılır:

\[
\frac{|E(X)|}{\sqrt X}
\leq
C+\frac{\log(2\pi)}{\sqrt X}
\]

Burada:

\[
C=
1+\frac{\gamma}{2}
-\frac{\log(4\pi)}{2}
\]

ve yaklaşık olarak:

\[
C\approx 0.0230957
\]

olarak alınır.

Buna göre izleme sınırı:

\[
B(X)=C+\frac{\log(2\pi)}{\sqrt X}
\]

şeklinde tanımlanır.

Aracın görselleştirdiği normalize edilmiş doluluk oranı:

\[
R(X)=
\frac{|E(X)|}{\sqrt X\,B(X)}
\]

olarak hesaplanır.

Yorumlama:

- \(R(X)<1\): İncelenen noktada belirlenen sayısal sınır aşılmamıştır.
- \(R(X)=1\): İncelenen noktada sınır değerine ulaşılmıştır.
- \(R(X)>1\): İncelenen noktada sınır aşılmıştır.

**Önemli:** Sınırın sonlu sayıda örnekte aşılmaması, RH'nin doğruluğunu göstermez. Benzer şekilde, sayısal bir aşım gözlemlendiğinde bunun matematiksel bir karşı örnek olduğu sonucuna varılmadan önce kullanılan formülün varsayımları, kesme hataları ve sayısal hassasiyet incelenmelidir.

---

## 3. Hesaplama Yöntemleri

Araç, \(E(X)\) büyüklüğünü iki farklı matematiksel yaklaşım üzerinden hesaplar.

### 3.1. Aritmetik Yaklaşım: von Mangoldt Toplamı

İlk yöntem, von Mangoldt fonksiyonunun doğrudan hesaplanmasına dayanır.

Öncelikle Eratosthenes Eleği kullanılarak asal sayılar belirlenir. Ardından asal sayıların kuvvetleri üzerinden von Mangoldt fonksiyonu oluşturulur.

Chebyshev fonksiyonu:

\[
\psi(X)=\sum_{n\leq X}\Lambda(n)
\]

olarak tanımlanır.

Temel toplam aşağıdaki şekilde yeniden düzenlenebilir:

\[
\sum_{n\leq X}\Lambda(n)
\left(\frac{X}{n}-1\right)
=
X\sum_{n\leq X}\frac{\Lambda(n)}{n}
-\psi(X)
\]

Böylece:

\[
E(X)=
X\sum_{n\leq X}\frac{\Lambda(n)}{n}
-\psi(X)
-X\log X+(1+\gamma)X
\]

elde edilir.

Bu düzenleme, kümülatif toplamlar (`cumsum`) kullanılarak tek bir geçişte hesaplama yapılmasına olanak sağlar.

Hesaplama karmaşıklığı, kullanılan eleğin ve ön hesaplamanın maliyetine ek olarak, oluşturulan dizinin uzunluğu bakımından \(O(N)\) düzeyindedir.

### 3.2. Spektral Yaklaşım: Zeta Fonksiyonunun Sıfırları

İkinci yöntem, Riemann zeta fonksiyonunun trivial olmayan sıfırlarının sanal kısımlarını kullanır.

RH varsayımı altında sıfırlar:

\[
\rho_k=\frac12+i\gamma_k
\]

biçiminde ifade edilir.

İncelenen açık formül yaklaşımı:

\[
E_Z(X)=
\log(2\pi)
+
2\sqrt X
\sum_{k=1}^{K}
\frac{\cos(\gamma_k\log X)}
{\frac14+\gamma_k^2}
\]

şeklindedir.

Burada:

- \(\gamma_k\): Trivial olmayan sıfırların sanal kısımları.
- \(K\): Hesaplamaya dahil edilen sıfır sayısı.
- \(X\): İncelenen parametre.

Paydadaki

\[
\frac{1}{\frac14+\gamma_k^2}
\]

katsayısı, sıfırların sanal kısımları büyüdükçe küçülür. Bu nedenle düşük yükseklikteki sıfırlar toplam üzerinde önemli bir etkiye sahip olabilir.

Ancak sonlu \(K\) ile elde edilen ifade, sonsuz sıfır toplamının kesilmiş bir yaklaşımıdır. Kesme hatası ve açık formülün diğer terimleri ayrıca değerlendirilmelidir.

---

## 4. İki Yaklaşımın Karşılaştırılması

RH İzleme Panosu'nun temel işlevlerinden biri, aritmetik ve spektral hesaplamaları aynı \(X\) değerleri üzerinde karşılaştırmaktır.

| Yöntem | Matematiksel temel | Kullanılan veri |
|---|---|---|
| Aritmetik | von Mangoldt toplamı | Asal sayılar ve asal kuvvetleri |
| Spektral | Zeta fonksiyonunun sıfırları | \(\gamma_k\) değerleri |

İki hesaplama arasındaki fark:

\[
\Delta(X)=E(X)-E_Z(X)
\]

olarak incelenebilir.

Bu farkın değerlendirilmesinde aşağıdaki faktörler önemlidir:

1. Kullanılan sıfır sayısı \(K\).
2. Sıfırların sayısal hassasiyeti.
3. Aritmetik toplamın hesaplama hassasiyeti.
4. Açık formüldeki kesme ve hata terimleri.
5. Hesaplamanın gerçekleştirildiği \(X\) aralığı.

İki yaklaşımın birbirine yakın sonuçlar vermesi, seçilen hesaplama koşulları altında sayısal tutarlılığa işaret eder. Ancak bu durum RH'nin ispatı anlamına gelmez.

---

## 5. Riemann Hipotezi ile İlişkisi

Riemann Hipotezi'nin temel iddiası, zeta fonksiyonunun bütün trivial olmayan sıfırlarının gerçek kısmının \(1/2\) olmasıdır.

Bir sıfırın gerçek kısmının \(1/2\)'den farklı olması, uygun açık formül bağlamında hata teriminin büyüme davranışını değiştirebilir.

Özellikle:

\[
\operatorname{Re}(\rho)>\frac12
\]

olan bir sıfırın katkısı, normalize edilmiş hata terimi üzerinde yaklaşık olarak:

\[
X^{\operatorname{Re}(\rho)-1/2}
\]

ölçeğinde bir büyüme oluşturabilir.

Bu nedenle hata teriminin büyüme davranışını incelemek, RH'nin öngördüğü asimptotik yapı açısından anlamlıdır.

Bununla birlikte, sonlu bir hesaplama aralığında böyle bir büyümenin gözlemlenmemesi, kritik doğru dışında sıfır bulunmadığını göstermez.

---

## 6. Teknik Altyapı

Proje Python kullanılarak geliştirilmiştir.

| Kütüphane | Kullanım amacı |
|---|---|
| NumPy | Sayısal diziler ve kümülatif toplamlar |
| mpmath | Yüksek hassasiyetli matematiksel hesaplamalar |
| Matplotlib | Grafikler ve sayısal görselleştirme |
| Tkinter | Grafiksel kullanıcı arayüzü |
| Eratosthenes Eleği | Asal sayıların belirlenmesi |

### Hesaplama Akışı

1. Belirlenen maksimum \(X\) değeri için asal sayılar oluşturulur.
2. Asal sayıların kuvvetlerinden von Mangoldt dizisi elde edilir.
3. Chebyshev fonksiyonu ve ağırlıklı toplam hesaplanır.
4. \(E(X)\) değerleri oluşturulur.
5. Zeta fonksiyonunun ilk \(K\) trivial olmayan sıfırı kullanılarak spektral yaklaşım hesaplanır.
6. İki yaklaşım karşılaştırılır.
7. Normalize edilmiş hata ve sınır ilişkisi grafik üzerinde gösterilir.

---

## 7. Kurulum ve Çalıştırma

### Gereksinimler

- Python 3.8 veya üzeri
- NumPy
- mpmath
- Matplotlib
- Tkinter

### Bağımlılıkların yüklenmesi

```bash
pip install numpy mpmath matplotlib
```

Tkinter çoğu Python dağıtımında hazır gelir.

Linux sistemlerinde eksik olması durumunda:

**Debian / Ubuntu:**

```bash
sudo apt install python3-tk
```

**Fedora:**

```bash
sudo dnf install python3-tkinter
```

### Uygulamayı başlatma

```bash
python rh_izleme.py
```

---

## 8. Bilimsel Sorumluluk ve Sınırlamalar

Bu proje, analitik sayı teorisi alanındaki bir problemi sayısal yöntemlerle incelemek amacıyla hazırlanmıştır.

Aşağıdaki ayrımlar özellikle korunmalıdır:

- Sayısal tutarlılık, matematiksel ispat değildir.
- Sonlu sayıda zeta sıfırının kullanılması, bütün sıfırların incelendiği anlamına gelmez.
- Grafik üzerinde sınır aşılmaması, RH'nin doğruluğunu kanıtlamaz.
- Hesaplama hassasiyeti, kesme hatası ve açık formülün geçerlilik koşulları sonuçların yorumlanmasında belirleyicidir.
- Bir sayısal anormallik, matematiksel karşı örnek olarak kabul edilmeden önce bağımsız biçimde doğrulanmalıdır.

**Projenin amacı bir hipotezi doğrulanmış ilan etmek değil, ilgili matematiksel ifadelerin sayısal davranışını şeffaf ve incelenebilir biçimde ortaya koymaktır.**

---

## 9. Projenin Kapsamı

RH İzleme Panosu, aşağıdaki alanlarda deneysel ve sayısal incelemeler yapılmasına olanak sağlayan bir araç olarak tasarlanmıştır:

- von Mangoldt fonksiyonunun sayısal analizi.
- Chebyshev fonksiyonunun davranışı.
- Riemann zeta fonksiyonunun trivial olmayan sıfırlarının katkıları.
- Aritmetik ve spektral ifadelerin karşılaştırılması.
- Normalize edilmiş hata terimlerinin incelenmesi.
- RH altında beklenen asimptotik davranışın sayısal gözlemi.

**Riemann Hipotezi hâlâ matematiğin en önemli açık problemlerinden biridir. Bu proje, söz konusu problemin belirli bir sayısal yönünü incelemek için geliştirilmiş deneysel bir analiz aracıdır.**
