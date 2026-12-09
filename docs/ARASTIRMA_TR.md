# OMNL — 8 Aralık 2026 matematiksel araştırma kaydı

## Kuruluş ve kararlar

ONL'nin üst seviye modeli OMNL: klasik sayı doğrusu, mevcut ONL ve yönlü üst ONL birlikte ele alınır. OMNL gösterimi $-n^-,\ldots,-2^-,-1^-,-0^-,\Omega_0,+0^+,+1^+,\ldots,+n^+$. $\Omega_0$ tek ortak kaynak referansıdır. Tarihsel üç durum ara koordinatları bağımsız uzaysal merkezler değildir. Üstten alta hesaplama önceliği, aşağıdan yukarı geri besleme ile birlikte çalışır. Katmanların tek içsel temsil altında kayıpsız birleştirilmesi özel koşullarda mümkündür; genel katman silme teoremi yoktur.

## Temel ONL ve UCM bağıntıları

$A=a+bE,\ B=c+dE,\ E^2=\tau I$; $AB=(ac+\tau bd)+(ad+bc)E$, $AB^{-1}=[ac-\tau bd+(bc-ad)E]/(c^2-\tau d^2)$ yalnız payda sıfır değilse. ONL-NULL skaler izdüşüm sıfırı ile cebirsel sıfırı ayırır. ONL-MT $T_{\chi\to\eta}(a)=a+\chi-\eta$; ONL-SR $J=(F;\sqrt{I-F^\dagger F})$ izometrisi (kontraksiyon koşulu altında); ONL-QD $\operatorname{Tr}(\rho AB^{-1})$; ONL-LAW-001 kaynak özdeşliği rejimi, klasik sıfır bölümü değildir. SIM indeks/sıra/referans; SORT jet $J(p)=(p,p',p''/2)$, $E^3=0$, $M=J(p)J(q)+J(q)^2$; AS/RAD etkin kaynak/rank; X1/X2 artık ve kesme hatası.

$$i\dot X=H_{ONL}(t,X)X+N(X)+\kappa BW(X)B^TX$$

$N_j=.25|X_j|^2X_j/(1+|X_j|^2)$; $w_{ij}=1+.25\|X_i-X_j\|^2$; $r=.65+.1q$, $\theta=7t+.65q$; geometrik metrik $ds^2=dr^2+f_K(r)^2d\lambda^2$, $f_{-1}=\sinh r,f_0=r,f_1=\sin r$. R05 simetrik kenar süpürmesinde $M=(A_i+A_j)/2$, $D=A_i-A_j$, $c=\kappa\|D\|^2/4$ (doğrusal olmayan ek katsayı), uygun toplam faz $Q$ ile $M\pm QD/2$. Özgün kod, toplam faz ve tüm parametreler için birincildir.

## R01 — Üstten alta öncelik

24 geometri/kuplaj/başlangıç koşulu × 3 politika × 2 çözünürlük = 144 çözüm. 28.080 toplam adım; her politika 6240 ince + 3120 kaba adım. İnce SORT anahtar sayısı her politikada 140505, ortalama 4 etkin mod. İnce top–bottom farkı en çok 9.2736254e−12. Top 5.05765 s, bottom 5.13567 s, R05 SORT 5.16090 s. Top-bottom farkı yaklaşık %1.52; tek ölçüm. Bu uygulama üst katman önceliğine göre kenar sıralamasını değiştirir, alt katmanı otomatik eleyen genel hiyerarşik çözüm değildir.

## Klasik / kuantum simülasyonu / OMNL

$7\times2$ kompleks durum; $T=.2$, $K=-1,0,1$, $\kappa=1,10,100,1000$, $\epsilon=0,.05$. Klasik DOP853, 4 kübit eşdeğeri 16 genlikli dolgu ve Hermit matris üsteliyle durum vektörü simülasyonu, OMNL R05 üstten alta kapalı çevrim. 24/24 klasik ve OMNL; ilk kuantum çözünürlüğü 18/24, inceltilmiş 24/24. Maksimum referans farkları sırasıyla 7.898118e−8, 9.309526e−6, 5.537199e−6; toplam süreler 3.7594, 7.9221 (tekrarlar dahil), 5.4234 s. Eşlenmiş hata maliyet testi değil. QPU ölçülmedi.

Simetrik durum $X_i=y/\sqrt7$ için $B^T\mathbf1=0$, tüm kenar farkları sıfır: 14→2 kompleks katsayı (%85.714 azalma). 12 simetrik koşul maksimum referans farkı 7.790111e−11; 504 yerine 7620 RHS değerlendirmesi, .0108246 s vs .411332 s. Bu bilinen invariant altuzay indirgemesidir, OMNL'ye özgü evrensel hız kanıtı değildir.

## Deney 3 (geçici açıldı, tekrar kapandı)

$A_F=a_F+b_FE$, $E^2=1$. $a,b$ çift/tek Hamming pariteli tatmin sayılarıdır. $A_F=A_{F|x=0}+EA_{F|x=1}$, serbest $k$ değişken için $(1+E)^k$, bağımsız bileşenlerde çarpım; $a+b>0$ iff SAT. $S=a+b,D=b-a$; $a=(S-D)/2,b=(S+D)/2$. 44 arşiv girdisi, 25 rastgele 3-SAT, 12 ek stres girdisi (40–80 değişken, 10000 çağrı sınırı). Bütçe aşımı UNKNOWN. R01 DPLL-benzeri koşullama ve önbellek içerir; bütün ONL yöntemleri uygulanmadı.

R02 karşı örneği: $n=9k,m=12k$, giriş $O(k\log k)$ bit, ilk $k$ dallanma seviyesinde $2^d$ farklı artık formül; $\ge2^{k+1}-1$ çağrı. $k=1..12$ ön ek, $k=1..5$ tam çözüm; kolay SAT ailesi. Bu, R01 kesin sayım yöntemine özgü engeldir; bütün OMNL gerçekleştirimlerine veya tanıkta duran karar algoritmalarına alt sınır değildir. **P vs NP açık, Deney 3 kapalı.**

## Deney 1 (geçici açıldı, tekrar kapandı)

$$H=\begin{pmatrix}0&g_Q&0\\g_Q&0&g_C\\0&g_C&0\end{pmatrix},\quad S=(Q+C)/\sqrt2,\quad D=(C-Q)/\sqrt2$$

Ortogonal dönüşümde $G_{SM}=(g_Q+g_C)/\sqrt2$, $G_{DM}=(g_C-g_Q)/\sqrt2$, $G^3=\omega^2G$, $\omega=\sqrt{g_Q^2+g_C^2}$. 9 parametre, 401 zaman örneği. Sonlu homojen FLRW: $H_m=a^{-3}T+a^3V$, $T=(p_Q^2+p_C^2)/2$, $V=(x_Q^2+x_C^2+g x_Q^2x_C^2)/2$, $A=\ln a$, $\rho=\Lambda+a^{-6}\langle T\rangle+\langle V\rangle$, $p=-\Lambda+a^{-6}\langle T\rangle-\langle V\rangle$, $H=\sqrt{\rho/3}$, $i\Psi'=H_m\Psi/H$. $P_{s,r}=(I+s\Pi_Q)(I+r\Pi_C)/4$; tek parite sektörü kesin %75 boyut azaltımı. R01 24 çözüm.

R02: $U=e^{i3AD/2}$, $D=\sum(xp+px)/2$, $\Psi=U\Phi$, $H_s=T+V_{quad}+(g/2)e^{-3A}x_Q^2x_C^2$, $i\Phi'=(H_s/H+3D/2)\Phi$. 28 sonlu çözüm; 29184 adım (önceki görüşme kaydı). İnce hareketli tabanda 56–72 seviyeye kadar; ham CSV'ler kaynak birincildir. $\rho'=-6e^{-6A}\langle T\rangle\le0$ ve $\|(I-P_N)\Phi\|^2\le8E_s(0)/(N+1)$ düzenli normalize çözüm için; bu tek başına Galerkin evrimi yakınsaması değildir.

$g=0$ Gaussian: $X'=3X+2C/H$, $P'=-3P-2C/H$, $C'=(P-X)/H$, $XP-C^2=1/4$, $q\le\tanh^2(3A/2)$, iki osilatör kuyruğu $\le2q^{\lceil N/2\rceil}/\sqrt{1-q}$. Koşullu enerji normu: $z\le e^{\int L}[z(0)+\int\|H_m^{1/2}R\|+\sum J]$. Tam sertifikalı integral ve genel etkileşimli sonsuz Fock çözümü açık. **Genel GR–QFT birleşimi ispatlanmadı; Deney 1 kapalı.**

## Sonraki ortak araştırma

[Clifford, lif taşıması, adaptif tensör ve birleşik UCM](ORTAK_UCM_TR.md). OMNL ve OONL üst modelleri için ortak çalışma, yeni bağımsız deney değildir. Fiziksel kuantum hızlanması hipotez, doğrulama yok.
