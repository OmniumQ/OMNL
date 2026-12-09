# Deney 1 — ONL R9 ile karşılaştırmalı yeniden hesaplama

## Kapsam ve tekrar üretim
UST özel sayısal sabitleri ve ONL-AS optimizasyonu kullanılmadı. Deney 1'deki fenomenolojik parametreler yalnızca kendi eski modellerinin sınanması için korunmuştur. Bir fiziksel kuram veya ölçülmüş kaynak kanalı olarak kabul edilmez. Arşivde 8 erişilebilir Deney 1 revizyon klasörünün özgün girdileri, 15 yeniden çalıştırılan programın çıktıları ve yeni hesaplar bulunur. R4, R8, R11–R13 için ayrı çalıştırılabilir Deney 1 klasörleri bulunmadı. Bunların bazı analitik limitleri `extra.py` ile yeniden örneklendirildi; tam eski ham veri yerine geçmez.

Python 3 + NumPy, SciPy, pandas, mpmath, SymPy. Arşivi açtıktan sonra dizin içinde:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python replay.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python extra.py
```
`replay_summary.json`: eski 15 programın çıkış kodları (15/15 sıfır), 58 CSV karşılaştırması (57 byte-level özdeş, semiclassical_finite.csv farklı; H_final farkı ≤4.08e-14, constraint farkı ≤1.59e-11). Bazı CSV envanterleri ve eşleme tabloları yalnızca kopyalanmış referanslardır; 58 dosyanın hepsinin yeniden üretildiği iddiası yoktur. `inventory500.csv` matematik 100, GR 200, QFT 200 kayıtlarını bire bir karşılaştırır. 500 kayıt aynı, ancak hepsi bağımsız bir test veya yeni çözüm değil: matematik 76 D, 16 M, 8 B; QFT 164 PASS, 13 EVAL, 23 OPEN. Yeni R9 modeline başlık başlık tüm 500 çapraz uygulaması yapılmadı. 7.449 satır toplamı birbiriyle örtüşen arşivleri ve kopyalanmış envanterleri içerir; bağımsız hesap sayısı değildir.

## Yeni hesaplar
`checks.csv`: 1294 ana test, 1293 geçti. Bir spektral diagonalization karşılaştırmasının göreli hatası 1.036537e-12, tolerans 1e-12. İlk sonucu sakladık. `extra_checks.csv`: 264 ek kontrol, 264 geçti; bunun 108'i aynı 108 spektral örnekte kararlı rasyonelleştirilmiş formülün 200 basamaklı referansla kontrolüdür. Maksimum göreli hata 2.55725e-16. `all_checks.csv`: 1558 kontrol, 1557 geçti. Tolerans sonradan değiştirilmedi; yeni hesap yöntemi ayrı kaydedildi. Bu testler bağımsız fiziksel keşifler değildir.

- Kaynak cebiri R(E)=C⊕E, I²=0, f(a,u)=(f(a),f'(a)u): eski R3 yardımcı alanın türevleri ve GR dinamiklerinin g parametre hassasiyetleri; `auxiliary_jet.csv`, `GR_jet_evolution.csv`, `loop_jet.csv`. 11 eski skaler GR çözümü. Jetler birinci mertebe otomatik türevdir, yeni fizik üretmez.
- Pozitif spektral tamamlama: eski G(x)=(m²+x+x²)^-1. Pozitif K için Gv(x)=<v,(x+K)^-1v>, xGv→||v||², eski modelde sıfır. K=[[Z*m²+g²,g],[g,1]], Z=1+g²>0. Gnew=Z[(x+K)^-1]00, inverse m²+x-(g²/Z)*x²/(1+x); m² ve x terimleri aynı, x² işareti farklı. Gnew iki pozitif kalıntılı kutba sahip; 108 örnek. Eski fiziksel propagatörü aynen üretmez. `positive_spectral_completion.csv`, `spectral_precision.csv`.
- Wilson matrisleri W=VV^T (M pozitif varsayımı). Tek yön rank1, çoklu yön rank≤min(2,k), W12²≤W11 W22; 64 örnek. `Wilson_multimode.csv`. Kuplajlar sentetik; karanlık sektör ölçümü değil.
- R10 üç durumlu örnekte P(t)=U(t)P0U*, H(t)=U H0 U*+i Udot U*. R=Q(H-i Pdot)P=U Q0 H0 P0 U*, dolayısıyla hızlı koordinat değişimi kendi başına geçiş yaratmaz. 144 kayıt, normalize hız 0–1e12; mutlak iptal hatası yüksek hızda ~4.24e-5, ölçekli kontrol ve kararlı invariant ayrı. p_out≤sin²(min(pi/2,∫||R||dt)), hbar=1. `dynamic_source.csv`. Bu hız fiziksel mikroskobik frekans ölçümü değildir. 
- Stokastik yoğunluk denklemi -i[H,rho]-(sigma²/2)[D,[D,rho]]: `stochastic_density.csv`, `stochastic_energy.csv`. Gürültü enerji alışverişi hesaba katılmadan GR korunum yasasına eklenemez. 36 eski R10 parametreli örnek + 5 koherent örnek.
- Sonlu Fock GR: eski iki homojen osilatör modeli, 10,16,24,32,40 mod/kol ve g=0,.5,2. P x² P, P p² P Galerkin projeksiyonu; 15 örnek, H_final kesim duyarlılığı; `Fock_GR_Galerkin.csv`. a=2'ye kadar çözülür. Enerji ve Friedmann kısıtları sayısal doğrulandı. NEC=2<K>/a³>=0, düz GR'de Hdot<=0. Sonlu model continuum, renormalizasyon, anomali veya tam kuantum kütleçekimi değildir. Kenar olasılığı bir hata göstergesidir, kesin sonsuz boyut hatası değil.
- `cycle_reassessment.csv` 12 eski R7 modelinde kök ve türev; NEC bounce negatif ve dönüş noktasında eski adyabatik cs² negatif; pozitif kinetik varsayım altında gradyan kararsızlığı uyarısı. Bu akışkan modeli tam perturbasyon teorisi değildir. `phase_reassessment.csv`: eski ΛCDM oranının açısı pi'ye gider, tam çevrim üretmez.
- `barrier_jet.csv`, `relativistic_recheck.csv`, `mass_time_scaling.csv`, `heat_kernel.csv`, `vacuum_recheck.csv`: eski limitler, tünelleme log hesabı, kütle/öz zaman oranı, kompakt boyut spektral boyutu, vakum iptali. Vakum hedef değeri giriş olarak konmuştur; hesap fiziksel sabiti açıklamaz. Higgs beklenti değeri ölçeklemesi oyuncak sabit-enerji örneği; zaman-madde dönüşümü değildir.
- `one_way.csv`: sonlu kapalı üniter sistemde ||U12||_F²=||U21||_F², kesin tek yönlü aktarımın karşı örneği değil, engeli. Sonsuz veya açık sistemler bu ispat kapsamı dışında.
- `infinite_schur.csv`: C_j=j+1, b_j=g√(1-r²)r^j, g=.5. ∑|b_j|²/(x+C_j) kesim kuyruğu ≤g² r^(2N)/(x+N+1), x>=0. 48 örnek, sayısal yuvarlama toleransı ayrıca. Sonsuz alan QFT'si değil, sınırlı kuplajlı örnek operatör.
- `structure_checks.csv`: geometri (blow-down), Lie (dönme), simplektik cotangent lift, dış cebir Gram normu, kaynak cebiri operatör temsili, kategori uyumluluğu, koşullu beklenti, pozitif projeksiyon kusuru ve iki sektör Connes normu; d=2,3,4,5,8,16,32,64. Tüm 11 ONL matematik alanı ortak temsilde yer alır, her 500 fizik başlığı ile tüm 11 alanın çapraz denetimi yapılmadı.

## Sınırlamalar
Aksiyomlardan fiziksel eylemin zorunlu türetimi, kovaryant stres-enerji renormalizasyonu, BRST/gauge yapısı, etkileşimli sonsuz boyutlu alan, tam GR-QFT birleşimi, fiziksel kaynak, karanlık sektör, gözlemsel tahmin, QEC ve ısı çözümü kanıtlanmamıştır. Kaynak cebiri standart kare-sıfır genişletme; spektral ve jet sonuçları mevcut matematikten türetilir. UST yeniden açılmadı. Deney 1 karşılaştırmalı denetim olarak çalıştırıldı; yeni bir fiziksel kuram doğrulanmadı.

## Literatür referansları
Donoghue, Phys. Rev. D 50 (1994), DOI 10.1103/PhysRevD.50.3874, https://arxiv.org/abs/gr-qc/9405057
Hu & Verdaguer, Living Reviews in Relativity (2008), https://doi.org/10.12942/lrr-2008-3
Koehn et al., Phys. Rev. D 93 (2016), https://doi.org/10.1103/PhysRevD.93.103501
Källén–Lehmann representation, https://qft.org/foundations/kallen-lehmann/
