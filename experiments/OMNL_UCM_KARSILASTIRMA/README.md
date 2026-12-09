# OMNL / ONL-UCM — ortak dinamik modelde klasik, kuantum ve birleşik hesaplama
2026-12-08. Yeni deney açılmadı; kapalı deneyler çalıştırılmadı. Kaynak: OMNL_R01/run.py, r02_model.py, onl_sort.py, onl_as.py (aynen kopya); R05 README ve ONL_DENEY12_ZERO_R01/README.md. 

## Yöntem
Aynı 7x2 kompleks durum, T=.2, K=-1,0,1, k=1,10,100,1000, eps=0,.05 (24 koşul). R02 durum bağımlı yerel ve kenar Hamiltonyeni korunur. Klasik DOP853 rtol=1e-9; referans DOP853 rtol=1e-12, ikisinde atol=rtol*.01. Referans kesin çözüm değil. Kuantum: 16 bileşenli (4 kübit) durum vektörü, iki ek durum bağlantısız, durum bağımlı Hamiltonyen klasik geri beslemeyle her adım yeniden hesaplanır, Hermit matris üstelinin orta nokta formu uygulanır. Simülasyon tam genlik erişimi kullanır; gerçek QPU, kapı derinliği, ölçüm, hata düzeltme ve yükleme maliyeti ölçülmedi. OMNL: R05 üstten alta sıralama, AR, AS, RAD, üniter alt akışlar, dinamik geometri ve çift yönlü kuplaj; N=max(40,int(.4*k)) ve 2N; tolerans .01, kesme bütçesi .01/(2N). Yeni aritmetik tanımlanmadı. Tam 44 yöntem ve tüm ONL bileşenlerinin ortak çalıştırılabilir sözleşmesi mevcut değil; bu benchmark mevcut kapalı çevrim gerçekleştirimidir, tam UCM iddiası yok. 

## Sonuç
24/24 klasik ve OMNL, 18/24 ilk kuantum çözünürlüğünde 1e-5 referans farkı hedefini karşıladı. Kalan 6 kuantum koşulu adım sayısı artırılarak 24/24'e ulaştı (max 9.309526e-6). İlk ince OMNL max 5.537199e-6, klasik 7.898118e-8. İlk ince toplam süreler 3.7594 s, 2.4718 s, 5.4234 s; kuantum hedefe ulaşmak için ince hesap ve tekrar toplamı 7.9221 s (referans, kaba çözüm hariç), karşılaştırma tek yürütüm, aynı hataya tam eşlenmiş performans testi değildir. Klasik integratörün bazı reddedilen deneme adımlarında taşma uyarısı var, kabul edilen çözümler sonlu. OMNL max norm dengesi 2.0659e-12, kuantum norm hatası 3.3555e-12, dolgu sızıntısı 0. 

## Kesin simetri indirgemesi
B^T 1=0. x_i=y/sqrt(7) olduğunda tüm yerel dinamikler aynı, tüm kenar farkları ve kuplajlar sıfırdır. Eşit başlangıç durumları bu altuzayda kalır (yerel tekillik/varlık; norm korunumu ile sonlu boyutta global). 14 kompleks katsayı yerine 2; %85.714 temsil boyutu azalması, k'dan bağımsız tam indirgeme. equal_target.py 12 simetrik koşulda indirgenmiş DOP853'ü çalıştırır, max referans farkı 7.790111e-11, toplam 504 RHS vs tam klasik 7620, tek çalıştırmada .0108246 s vs .411332 s. Bu özel simetri sınıfı; klasik yöntem de aynı invariant altuzayı kullanabilir, OMNL'ye özgü genel hız kanıtı değildir. 

## Genel sınır
Turing-hesaplanabilir toplam karar operatörü tüm matematiksel karar problemlerini çözemez (durma problemi). OMNL hesaplanabilir bir yöntemse bu sınır geçerlidir; BQP de hesaplanabilir. Evrensel hesaplama ifadesi ile tüm problemleri çözme yeteneği farklıdır. Kaynak Sayı ücretsiz oracle kabul edilmedi. Deney 3 kapalı, P=NP iddiası yok.

## Tekrar
OPENBLAS_NUM_THREADS=1 python benchmark.py
OPENBLAS_NUM_THREADS=1 python equal_target.py
Python NumPy, SciPy, pandas. results.csv, summary.json, equal_target.csv ve log dosyaları ham sonuçlardır.
