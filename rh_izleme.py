"""
RH izleme panosu  -  Alpoge'nin notundaki (madde 5) von Mangoldt toplami uzerine

    E(X) = sum_{n<=X} Lambda(n) * (X/n - 1)  -  X log X  +  (1+gamma) X

Riemann'in acik formulunden:
    E(X) = log(2 pi) + 2 sqrt(X) * sum_k cos(gamma_k ln X) / (1/4 + gamma_k^2)   (sifirlar 1/2 + i gamma_k ise)
Yani RH dogruysa:   |E(X)| / sqrt(X)  <=  C + log(2 pi)/sqrt(X),   C = 1 + gamma/2 - log(4 pi)/2 = 0.023095...
Bir sifir Re > 1/2'de olsaydi E(X) bu sinirin ustune, X^(Re-1/2) hiziyla cikardi.

NOT: Bu, Alpoge'nin ispati degildir (o 17 milyon satirlik Lean kodu). Bu pano yalnizca notta gecen
tek hesaplanabilir ifadeyi izler; sinirin altinda kalmasi bir kanit degil, sayisal bir tutarlilik gostergesidir.

Gereken: pip install numpy mpmath matplotlib
"""
import math
import threading
import numpy as np
import mpmath as mp

# ---------------------------------------------------------------------------
# Sabitler
# ---------------------------------------------------------------------------
# Euler-Mascheroni sabiti (gamma). Riemann acik formülünde ve RH sınırında geçer.
GAMMA = 0.5772156649015329
# log(2*pi): Riemann açık formülünün sabit terimi.
LOG2PI = math.log(2 * math.pi)
# RH doğruysa |E(X)|/sqrt(X) için asimptotik üst sabit.
# C = 1 + gamma/2 - log(4*pi)/2  =>  yaklaşık 0.0230957...
# Bu sayı, "sıfır katkılarının" toplamının büyüklüğünü sınırlar.
C_RH = 1 + GAMMA / 2 - 0.5 * math.log(4 * math.pi)      # = 0.0230957...


# ---------------------------------------------------------------------------
# Veri hazırlama
# ---------------------------------------------------------------------------
def veri_hazirla(N=2_000_000, K=60, nokta=6000, ilerleme=print):
    """
    E(X)'i iki farklı yoldan hesaplar:

    1) ASAL TARAFI (aritmetik):
       - Eratosthenes eleği ile asalları bulur.
       - von Mangoldt fonksiyonu Lambda(n)'i doldurur:
             Lambda(p^k) = log(p),  diğer n'lerde 0.
       - psi(x) = sum_{n<=x} Lambda(n)  (Chebyshev fonksiyonu)
       - s1(x)  = sum_{n<=x} Lambda(n)/n
       - E(X)   = X*s1(X) - psi(X) - X*log(X) + (1+gamma)*X
         (Bu, nottaki von Mangoldt toplamının yeniden düzenlenmiş hâli.)

    2) SIFIR TARAFI (açık formül):
       - İlk K nontrivial sıfırın sanal kısmı gamma_k'yı mpmath ile hesaplar.
       - E_z(X) = log(2*pi) + 2*sqrt(X) * sum_k cos(gamma_k*log X)/(1/4 + gamma_k^2)
       - RH doğruysa bu iki hesap örtüşmelidir (sayısal doğrulama).

    Dönen sözlükte:
       xs   : örneklenen X değerleri (log-uzayda, geometrik)
       E    : asal taraftan E(X)
       Ez   : sıfır tarafından E(X)
       r    : E/sqrt(X)       (RH sınırıyla karşılaştırılacak normalize değer)
       rz   : Ez/sqrt(X)
       B    : RH sınırı  C_RH + log(2*pi)/sqrt(X)
       oran : |E| / (sqrt(X)*B)   (1'i aşarsa sınır aşılır)
       oran_max : oran'ın kümülatif maksimumu (animasyon için)
       Emax : |E|'nin kümülatif maksimumu (log-log grafik için)
       gam  : kullanılan sıfırların gamma_k değerleri
    """
    # --- 1) Asal eleği ve Lambda(n) hesabı ---------------------------------
    ilerleme("Asal eleme ve Lambda(n) hesabi...")
    sv = np.ones(N + 1, bool)          # True = asal adayı
    sv[:2] = False                     # 0 ve 1 asal değil
    for i in range(2, int(N ** 0.5) + 1):
        if sv[i]:                      # i asalsa katlarını ele
            sv[i * i::i] = False
    pr = np.nonzero(sv)[0]             # asal sayılar

    lam = np.zeros(N + 1)              # Lambda(n) dizisi
    lam[pr] = np.log(pr)               # asallarda Lambda(p) = log p

    # Asal kuvvetleri: Lambda(p^k) = log(p), k>=2
    for p in pr[pr <= int(N ** 0.5)]:
        p = int(p); q = p * p
        while q <= N:
            lam[q] = math.log(p)
            q *= p

    # n=0 indeksini 1 yaparak bölme/log sıfır hatalarını önle (kullanılmıyor ama güvenli).
    n = np.arange(N + 1); n[0] = 1

    psi = np.cumsum(lam)               # psi(X) = sum_{n<=X} Lambda(n)
    s1 = np.cumsum(lam / n)            # sum_{n<=X} Lambda(n)/n

    # --- 2) Örnekleme: X uzayında log-aralıklı noktalar ---------------------
    # Nokta sayısı 6000; X'ler 1000 ile N arasında geometrik (log) dağılır.
    # Bu, "küçük X'te yoğun, büyük X'te seyrek" bir görünüm verir; E(X) salınımı
    # log X'te periyodik olduğundan bu örnekleme doğaldır.
    xs = np.unique(np.geomspace(1000, N, nokta).astype(np.int64))
    x = xs.astype(float)

    # Asal taraftan E(X)
    E = x * s1[xs] - psi[xs] - x * np.log(x) + (1 + GAMMA) * x

    # --- 3) Sıfır tarafı: ilk K sıfır ile açık formül ----------------------
    ilerleme(f"{K} sifir hesaplaniyor (mpmath)...")
    # mp.zetazero(k) -> k. nontrivial sıfır 1/2 + i*gamma_k
    # Yalnızca sanal kısmı gamma_k'yı alıyoruz (RH varsayımı altında Re=1/2).
    gam = np.array([float(mp.im(mp.zetazero(k))) for k in range(1, K + 1)])

    # Dış çarpım: her (X, gamma_k) çifti için cos(gamma_k * log X)
    # Ağırlık: 1/(1/4 + gamma_k^2)
    # E_z = log(2pi) + 2*sqrt(X) * sum_k [cos(gamma_k log X)/(1/4+gamma_k^2)]
    Ez = LOG2PI + 2 * np.sqrt(x) * np.sum(
        np.cos(np.outer(np.log(x), gam)) / (0.25 + gam ** 2), axis=1
    )

    # --- 4) RH sınırı ve normalize oranlar --------------------------------
    sq = np.sqrt(x)
    B = C_RH + LOG2PI / sq                       # RH'nin öngördüğü sınır
    oran = np.abs(E) / sq / B                    # 1 => sınırda, >1 => aşım
    return dict(
        xs=x, E=E, Ez=Ez,
        r=E / sq, rz=Ez / sq, B=B,
        oran=oran,
        oran_max=np.maximum.accumulate(oran),    # animasyon için monoton maks.
        Emax=np.maximum.accumulate(np.abs(E)),
        gam=gam, N=N, K=K
    )


# ---------------------------------------------------------------------------
# Grafik panelleri
# ---------------------------------------------------------------------------
def panelleri_kur(fig, d):
    """
    4 panelli şekli kurar. Dönen `ciz(j)` fonksiyonu, ilk j noktayı çizer;
    böylece animasyon kare kare ilerletilebilir.
    """
    bg = "#1e1e1e"
    fig.patch.set_facecolor(bg)
    axs = fig.subplots(2, 2).ravel()
    for a in axs:
        a.set_facecolor("#000")
        a.tick_params(colors="white", labelsize=8)
        for s in a.spines.values():
            s.set_color("#666")
    xs = d["xs"]
    a1, a2, a3, a4 = axs

    # --- Panel 1: E(X)/sqrt(X) iki yöntemle ------------------------------
    # Mavi = asal tarafı, Turuncu kesikli = sıfır tarafı.
    # Gri noktalı çizgiler = ±RH sınırı B(X).
    a1.set_title("E(X)/√X : asallardan (mavi) ve sıfırlardan (turuncu)", color="white", fontsize=9)
    a1.set_xscale("log")
    a1.plot(xs, d["B"], color="#888", ls=":", lw=1)
    a1.plot(xs, -d["B"], color="#888", ls=":", lw=1)
    l1, = a1.plot([], [], color="#4fa3ff", lw=0.9)             # asal tarafı
    l1z, = a1.plot([], [], color="#ff9800", lw=0.9, ls="--")   # sıfır tarafı
    a1.set_xlim(xs[0], xs[-1]); a1.set_ylim(-0.06, 0.06)

    # --- Panel 2: Sınıra doluluk oranı -----------------------------------
    # |E|/(sqrt(X)*B(X)); 1 çizgisi RH sınırıdır.
    # Yeşil = kümülatif maksimum (en yüksek doluluk).
    a2.set_title("Sınıra doluluk oranı |E|/(√X·B(X))  (1 = RH sınırı)", color="white", fontsize=9)
    a2.set_xscale("log")
    a2.axhline(1.0, color="red", ls="--", lw=1)
    l2, = a2.plot([], [], color="#2a6f97", lw=0.6)    # anlık oran
    l2m, = a2.plot([], [], color="#00ff7f", lw=1.6)   # kümülatif maks.
    a2.set_xlim(xs[0], xs[-1]); a2.set_ylim(0, 1.15)

    # --- Panel 3: En büyük |E| (log-log) ----------------------------------
    # Kırmızı kesikli = RH sınırı ~ sqrt(X).
    # Mor noktalı = varsayımsal Re=0.55 sıfırı olsaydı ~ X^0.55 büyümesi.
    # Yeşil = gözlenen kümülatif maksimum.
    a3.set_title("En büyük |E(X)| (log-log): gözlem ve sınırlar", color="white", fontsize=9)
    a3.set_xscale("log"); a3.set_yscale("log")
    a3.plot(xs, C_RH * np.sqrt(xs) + LOG2PI, color="#ff5555", ls="--", lw=1,
            label="RH sınırı  ~√X")
    a3.plot(xs, 0.01 * xs ** 0.55, color="#c77dff", ls=":", lw=1.2,
            label="varsayımsal: Re=0.55 sıfırı  ~X^0.55")
    l3, = a3.plot([], [], color="#00ff7f", lw=1.6, label="gözlenen")
    a3.set_xlim(xs[0], xs[-1])
    a3.legend(fontsize=7, facecolor="#222", labelcolor="white", loc="upper left")

    # --- Panel 4: İlk sıfırların ağırlığı --------------------------------
    # Açık formüldeki 2/(1/4+gamma^2) katsayısı: gamma büyüdükçe katkı küçülür.
    a4.set_title("İlk sıfırların ağırlığı 2/(1/4+γ²)", color="white", fontsize=9)
    g = d["gam"][:25]
    a4.bar(range(1, len(g) + 1), 2 / (0.25 + g ** 2), color="#ffd166")
    a4.set_xlabel("k. sıfır", color="white", fontsize=8)
    fig.tight_layout()

    # Animasyon çizici: j noktaya kadar olan kısmı günceller.
    def ciz(j):
        j = max(2, min(j, len(xs)))
        l1.set_data(xs[:j], d["r"][:j])
        l1z.set_data(xs[:j], d["rz"][:j])
        l2.set_data(xs[:j], d["oran"][:j])
        l2m.set_data(xs[:j], d["oran_max"][:j])
        l3.set_data(xs[:j], d["Emax"][:j])
        # Y eksenini gözlemlenen maksimuma göre ölçekle (en az 10).
        a3.set_ylim(1, max(10.0, float(d["Emax"][:j].max()) * 3))
    return ciz


# ---------------------------------------------------------------------------
# Durum çubuğu metni
# ---------------------------------------------------------------------------
def durum_metni(d, j):
    """j. noktadaki X, E, normalize değerler ve doluluk oranını tek satırda özetler."""
    j = max(1, min(j, len(d["xs"])))
    i = j - 1
    return (f"X = {d['xs'][i]:,.0f}   E(X) = {d['E'][i]:+.2f}   E/√X = {d['r'][i]:+.4f}   "
            f"doluluk = {d['oran'][i]:.2f}   en yüksek doluluk = {d['oran_max'][i]:.2f}")


# ---------------------------------------------------------------------------
# Tkinter arayüzü
# ---------------------------------------------------------------------------
def main():
    """
    Basit bir GUI:
      - N ve sıfır sayısı K girilir.
      - 'Hazırla' veriyi arka planda hazırlar (thread).
      - '▶ Oynat' animasyonu başlatır; her tick'te j artar ve grafikler güncellenir.
      - Doluluk oranı 1'i aşarsa uyarı verilir (muhtemelen sayısal hata).
    """
    import tkinter as tk
    from tkinter import messagebox
    import matplotlib
    matplotlib.use("TkAgg")
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure

    root = tk.Tk()
    root.title("RH İzleme Panosu (Alpöge notu, madde 5)")
    root.geometry("1200x800")
    root.configure(bg="#1e1e1e")

    # Uygulama durumu: d=veri, ciz=çizici, j=animasyon indeksi, calisiyor=animasyon bayrağı
    st = dict(d=None, ciz=None, j=2, calisiyor=False)

    # --- Üst kontrol çubuğu ------------------------------------------------
    ust = tk.Frame(root, bg="#1e1e1e", pady=6); ust.pack(fill=tk.X)
    tk.Label(ust, text="N:", fg="white", bg="#1e1e1e").pack(side=tk.LEFT, padx=(10, 2))
    e_n = tk.Entry(ust, width=10); e_n.insert(0, "2000000"); e_n.pack(side=tk.LEFT)
    tk.Label(ust, text="Sıfır sayısı:", fg="white", bg="#1e1e1e").pack(side=tk.LEFT, padx=(10, 2))
    e_k = tk.Entry(ust, width=5); e_k.insert(0, "60"); e_k.pack(side=tk.LEFT)
    btn_h = tk.Button(ust, text="Hazırla", bg="#0d6efd", fg="white"); btn_h.pack(side=tk.LEFT, padx=8)
    btn_o = tk.Button(ust, text="▶ Oynat", bg="#28a745", fg="white", state=tk.DISABLED); btn_o.pack(side=tk.LEFT)
    btn_s = tk.Button(ust, text="↺ Başa", bg="#6c757d", fg="white", state=tk.DISABLED); btn_s.pack(side=tk.LEFT, padx=6)
    tk.Label(ust, text="Hız:", fg="white", bg="#1e1e1e").pack(side=tk.LEFT, padx=(10, 2))
    hiz = tk.Scale(ust, from_=1, to=100, orient=tk.HORIZONTAL, length=140,
                   bg="#1e1e1e", fg="white", highlightthickness=0)
    hiz.set(10); hiz.pack(side=tk.LEFT)

    # Alt durum çubuğu
    durum = tk.Label(root, text="Önce 'Hazırla'ya bas.", fg="#f1c40f",
                     bg="#1e1e1e", font=("Consolas", 10))
    durum.pack(fill=tk.X)

    # Matplotlib tuvali
    fig = Figure(figsize=(11, 6.5), dpi=100)
    canvas = FigureCanvasTkAgg(fig, master=root)
    canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True, padx=8, pady=6)

    # --- Hazırlama bittiğinde ----------------------------------------------
    def hazirla_bitti(d):
        st["d"] = d
        fig.clf()                               # önceki şekli temizle
        st["ciz"] = panelleri_kur(fig, d)       # panelleri yeniden kur
        st["j"] = 2
        st["ciz"](2); canvas.draw_idle()
        durum.config(text="Hazır. ▶ Oynat'a bas.", fg="#00ff7f")
        btn_h.config(state=tk.NORMAL)
        btn_o.config(state=tk.NORMAL)
        btn_s.config(state=tk.NORMAL)

    # --- 'Hazırla' butonu --------------------------------------------------
    def hazirla():
        try:
            N = int(float(e_n.get())); K = int(e_k.get())
        except ValueError:
            return
        btn_h.config(state=tk.DISABLED)
        st["calisiyor"] = False

        # Ağır hesap arka planda; UI donmasın.
        def is_():
            d = veri_hazirla(N, K, ilerleme=lambda m: root.after(0, durum.config, {"text": m}))
            root.after(0, hazirla_bitti, d)
        threading.Thread(target=is_, daemon=True).start()

    # --- Animasyon tick'i ---------------------------------------------------
    def tick():
        if not st["calisiyor"]:
            return
        d = st["d"]
        st["j"] = min(len(d["xs"]), st["j"] + hiz.get())
        st["ciz"](st["j"]); canvas.draw_idle()
        durum.config(text=durum_metni(d, st["j"]))

        # Doluluk 1'i aşarsa: büyük olasılıkla sayısal hata.
        if d["oran_max"][st["j"] - 1] > 1.0001:
            st["calisiyor"] = False; btn_o.config(text="▶ Oynat")
            messagebox.showwarning("Sınır aşıldı",
                "E(X), RH'nin öngördüğü sınırı aştı.\nBu büyük olasılıkla sayısal bir hatadır "
                "(N çok büyükse kayan nokta hassasiyetini kontrol et).")
            return

        # Sonuna gelindi mi?
        if st["j"] >= len(d["xs"]):
            st["calisiyor"] = False; btn_o.config(text="▶ Oynat")
            durum.config(text=durum_metni(d, st["j"]) + "   [TAMAMLANDI: sınırın altında kaldı]")
            return

        # ~25 FPS
        root.after(40, tick)

    # --- Oynat / Duraklat ---------------------------------------------------
    def oynat():
        if st["calisiyor"]:
            st["calisiyor"] = False; btn_o.config(text="▶ Oynat"); return
        if st["j"] >= len(st["d"]["xs"]):
            st["j"] = 2
        st["calisiyor"] = True; btn_o.config(text="⏸ Duraklat"); tick()

    # --- Başa sar -----------------------------------------------------------
    def basa():
        st["calisiyor"] = False; btn_o.config(text="▶ Oynat"); st["j"] = 2
        st["ciz"](2); canvas.draw_idle()

    btn_h.config(command=hazirla)
    btn_o.config(command=oynat)
    btn_s.config(command=basa)
    root.mainloop()


if __name__ == "__main__":
    main()