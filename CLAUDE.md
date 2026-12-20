# gizmol

Araştırmacılar için molekül görüntüleyici, Gizmo motorunda (sahibin yan projesi, 2026-12-10'da açıldı). Lisans
MIT OR Apache-2.0. İlk hedef masaüstü. Sahibin isteği (2026-12-10): temiz, büyümeye açık mimari, biçimli kod,
herkesin rahatça katkı yapabileceği bir proje — yapı ve kurallar `CONTRIBUTING.md`'de (İngilizce, dışa dönük), modüllerin
haritası, gizmol'ün motordan kullandıkları ve kodun alışılmadık adlarının sözlüğü `ARCHITECTURE.md`'de: yeni bir modül ya
da alanın terimi olmayan bir ad eklenince orayı da güncelle (alanın terimi rustdoc'ta `#[doc(alias(...))]` olur).
Yol haritası `ROADMAP.md`'de (sahibin isteği, 2026-12-11: olgun bir program oluncaya kadar): aşama sırası ve her birinin
bitiş ölçütü orada; biten maddeyi işaretle, sırayı sahibe sormadan değiştirme.

- `core/` (`gizmol-core`): motordan bağımsız model; pencere olmadan karar verilebilen her şey burada ve burada
  test edilir. `model.rs` (Trajectory/Frame; PDB/mmCIF'te atomların kimliği `AtomLabel`, yazarların numarası; metinleri `name.rs`'in `Name`'i: her metin programda bir kez, atomda 4 bayt), `bead.rs` (iri taneli boncuk: `Trajectory::beads`, atomun yerine; boyu ve türü Martini tipinden ya da adından; renk paleti `sight.rs`'te denetli; GRO/PDB'de kalıntı içi uzaklık > 2,2 Å ya da Martini adlarıyla tanınır, `tell`; çizim `Particle` üstünden: yarıçap, renk, anahtar), `element.rs` (118 element; tablo ASE 3.30 veri dosyalarından
  üretildi, kaynaklar dosyada), `formats/` (`FORMATS` listesi: XYZ, PDB, mmCIF, BinaryCIF, GRO, SDF, MOL2, Amber topolojisi — `prmtop.rs`, `places: false`, yalnız `read_over` ile açılır; Amber koordinatları `amber.rs` (metin ya da `netcdf.rs`'in klasik NetCDF'i, ilk baytlara bakar); test dosyalarını `written-by-others.yml` AmberTools'a ürettirir, `core/tests/data/amber/make.sh`; GROMACS'ın run input'u `tpr.rs` (`places: true`; başlık XDR, gövde 119'dan beri GROMACS'ın kendi serileştiricisi; etkileşim türleri bugünkü numarayla, `ADDED` eski dosyanınkini çevirir; bağlar GROMACS'ın kimyasal bağ saydığı türler, SETTLE dahil; elementsiz atom boncuktur: tipi ve kütlesi `bead.rs`'e gider; martinize2'nin elastik ağı — ardışık olmayan kalıntıların BB–BB bağı — çizilmez), test dosyalarını on bir GROMACS sürümü yazar, `core/tests/data/gromacs/make.sh`; CHARMM/NAMD'in PSF'si `psf.rs` (`places: false`; sütunlar sözcük sözcük, segment zincir olur; element addan, kütle onaylar ya da düzeltir: `common::weighed`, `Element::of_weight` IUPAC ağırlıklarıyla; Martini tipleri çoğunluktaysa boncuk), NAMD'in ikili koordinatları `namdbin.rs` (hareket biçimi, `.coor`), topolojiden hemen sonra adı geçen PDB/GRO onun konumlarıdır (`read_over`'da `Placed`, uygulamada `Files::among`); test dosyalarını psfgen ve OpenMM yazar, `core/tests/data/charmm/make.sh`; LAMMPS `lammps.rs`: data dosyası (`places: true`; atom stili `Atoms # full` yorumundan ya da sütun sayısından, atomlar numara sırasında, molekül kalıntı olur, element tipin kütlesinden ve etiketinden) ve metin dump'ı (hareket biçimi; kare başı `ITEM: TIMESTEP`, bir öncekinin uzunluğu kadar ileride aranır, bulunmazsa sırayla okunur); `data.*`/`dump.*` adları da tanınır, test dosyalarını LAMMPS'in kendisi yazar, `core/tests/data/lammps/make.sh`; kategorilerin anlamı yalnız `mmcif.rs`'te (`Entry`), satırları `rows.rs`'in `Rows`'undan okur: `cif.rs` akış hâlinde CIF sözdizimi, `bcif.rs` sütunları sorulunca çözer (`msgpack.rs` üstünde; tek fark, RCSB'nin 5 basamaklı konumları 3'e yuvarlaması), `molecules.rs` SDF ile MOL2'nin ortağı: aynı molekülün kayıtları kare olur, farklı moleküllerde her kare bir molekülün atomlarını taşır, ötekiler `NOWHERE`'dedir (`Frame::has`, `Trajectory::is_of_several`); `common.rs` okuyucuların ortağı, adından element bulma `guessed`; hata satır numaralı. `MOTIONS` listesi: XTC, TRR, DCD — atomların kimliği olmayan kareler, `read_over` ile bir yapının üstüne açılır; `stored.rs` dosyayı parça parça okur ve karelerin yerini bulur: büyük dosyada aynı anda birçok yerden, parçalar birleşmezse baştan sırayla), `frames.rs` (`Frames`: bellekte ya da istendiğinde okunan kareler; `at(k)` ile sorulur, döngü içinde atom başına değil bir kez; kareden kare yapan `map`/`made` kaynağı `once` ile okur: yalnız sonuç saklanır; oynarken sonraki kare `ahead` ile ayrı iş parçacığında), `unit_cell.rs`
  (`Filling`: `Box` dosyanın benzetim kutusu, `Crystal` birim hücre, `Compact` bütünlenmiş moleküllerin doldurduğu Wigner–Seitz
  hücresi; `Lattice::nearest` en yakın görüntü), `whole.rs` (`Trajectory::whole`: moleküller ilk karede bir kez bulunur — kutudan
  geçen bağlar `bonds::across` ve kalıntılar — her karede bütünlenir, 5 Å'dan yakın protein/DNA/RNA tek parça sayılır ve ortaya
  alınır; kare sonradan döndürülmüş ama kutusu döndürülmemişse moleküller iç içe girer, orta ve son karede bakılır: `Unmade::Turned`.
  Gerçek dosyalarla da sına: MDAnalysis'in `adk_oplsaa`'sı, 3,2 Å'dan uzun bağ kalmamalı), `motion.rs` (kareler birinin üstüne yatırılır: `Fit`; `Measuring` RMSD ve RMSF'yi kareler hangi sırayla gelirse
  gelsin biriktirir, `coarse_to_fine` önce bütün koşuyu seyrek gezer; ölçüt: numpy SVD ile 5e-7 Å içinde aynı), `smooth.rs` (E/Q: kare, komşularının ortalaması; `Frame::exact` o karenin
  kendisi ve ölçülen hep odur: uzaklık, DSSP, seçim. Atomun yolu kareden kareye izlenir, kalıntı ilk atomuyla gider: yoksa hızlı su kutuda kopar), `plot.rs`
  (grafiğin yuvarlak eksen sayıları ve her piksel sütununda çizginin en alçağı/en yükseği), `bonds.rs`
  (uzaklık + dosyanın CONECT'i), `style.rs` (gösterim biçimleri → Ball/Stick şekilleri; `SeeThrough` = şeridin çizdiği
  her şey + üstünde içi görünen yüzey, N'de şeritsiz, yalnız sitenin atomları), `pick.rs` (ışının ilk
  çarptığı top, tıklamanın seçime etkisi; en çok 4), `measure.rs` (uzaklık, açı, IUPAC işaretli dihedral; atomun
  tanımı), `polymer.rs` (amino asitler: N/CA/C'si olan kalıntı, peptit bağı > 2 Å zinciri böler; boncukta BB üçü birden, BB–BB > 5 Å böler; nükleotitler: C1′+C4′ ve
  P ya da O3′, O3′–P > 2 Å böler, O2′ varsa RNA), `secondary.rs`
  (sarmal/iplik: dosyanın HELIX/SHEET ya da `_struct_conf`/`_struct_sheet_range` kaydı, yoksa sadeleştirilmiş DSSP; boncuklarda `from_trace`: aynı merdiven/dönüş kuralları, H-bağı yerine BB izinin geometrisi, ubiquitin'de DSSP'yle 68/76;
  1AON'da yatırılanla %95 aynı, 11 ms), `cartoon.rs` (Catmull–Rom şerit, peptit düzleminden yön — boncukta izin kıvrımından: iplikte kıvrımın kendisi, sarmalda ona dik — kapalı yüzey; her
  köşe kendi amino asidinin/nükleotidinin sırasını taşır: önce bütün amino asitler, sonra nükleotitler, `Polymer::monomers`
  sırası; DNA/RNA: C4′'ten geçen burulmasız tüp + baza basamak, pürinde N1, pirimidinde N3), `surface.rs` (moleküler
  yüzey, 1,4 Å su: atom+su yarıçaplı toplar; ızgara noktasının topların birleşim kabuğuna uzaklığı kesin hesaplanır —
  en derinde olduğu topun açık yaması ya da iki topun kesişim çemberinin açık yayı — ve yüzey bunun 1,4 olduğu yer;
  üçgenler surface net. Testi: kabuğu nokta bulutuyla kaba kuvvet, krambinde her köşeye su sığar. `app/src/skin.rs` onu kendi iş
  parçacığında yaptırır ve saklar: anahtar yükleme + kare + çevrelenen atomlar (`Of`). Renk, site ve merkez (`Paint`) yüzeyi
  yeniden hesaplatmaz ama çizilecek hâli (`borders.rs` kesimi, site yaması, `.prepared()` ile yüklemeye hazır
  `MeshData`) yine orada hazırlanır; başka biçimde yüzey silinmez, `IsHidden` ile gizlenir (dönüş tek kare): C
  ve N'den sonra da `settle`. `borders.rs`: köşeleri ayrı renkten atomların olan üçgen, iki atomun vdW küresine eşit
  uzak çizgiden kesilir; sınır noktası iki yanın üçgenlerinde bit bit aynı. 1AON'da üçgen sayısını ikiye katlar. Hazır
  olana kadar ekrandaki çizim bütünüyle kalır (`View::is_behind`); kamera, haleler ve tıklama istenene değil
  ekrandakine bakar (`Placed`), oynatma bekler. Testte 5/H/kare sonrası `settle`. N'de yalnız sitenin yaması çizilir:
  motor arka yüzleri çizmediği için öndeki duvar kendiliğinden açık), `mesh.rs` (`TriMesh`: şerit ve yüzeyin ortak örgüsü,
  `owner` = amino asit ya da atom), `cells.rs` (27 hücrelik komşu arama, tek parça sıralı liste: bağlar, DSSP, yüzey), `colour.rs` (standart / zincir / gökkuşağı: atomların ve amino asitlerin
  renkleri; `Colouring::Own(Rgb)` birinin seçtiği renk, `ALL`'da yok: şerit, yüzeyin tamamı ve karbonlar, karbonu olmayan parçada her atom, `Plan::painted_whole`; adlar CSS'in, `colour/rgb.rs`; hidrofobiklik `colour/hydrophobicity.rs`, Kyte–Doolittle, Biopython'un tablosuyla aynı), `select.rs` (seçim dili; metin hâliyle
  saklanır, tıklama da metin yazar: `of_residues`, `of_chains`), `scene.rs` (çizim listesi: `Scene` = `Part`'lar — seçim,
  rol, uzaklıkların ölçüldüğü kare — ve ondan `Plan`: her atomu ve kalıntıyı hangi parça çiziyor. Bir atomu son parçası
  çizer; top şeridi/yüzeyi silmez, şerit/yüzey topun yerini alır. Yüzey parçası, zincirlerinin yüzeyinden kesilir; aynı
  atomların çevresindeki yüzey bir kez hesaplanır), `site.rs` (N: seçilenlerin kalıntılarına 5 Å içindeki bütün kalıntılar,
  su dahil; basıldığı karede bulunur, sabit kalır: listede `Role::Site`, H `Role::Hidden`). Bağ dereceleri: `Trajectory::orders`
  (`Order`: ikili, üçlü, aromatik; SDF ile MOL2 bütün bağları bildirir, `states_bonds`: mesafeden bağ eklenmez; mmCIF'in `_chem_comp_bond`'undan, kalıntı türü + atom adıyla `by_key` üzerinden; dosya hiç bildirmiyorsa
  — PDB, ya da 1EHZ gibi o kategorisi olmayan mmCIF — `dictionary.rs`: 20 amino asit + 8 nükleotidin CCD'deki ikili
  bağları, eski `O1P`/`O2P` adları da; ligandlar tek bağ kalır, ağ yok. 4HHB/1AON/1BNA'da PDB = mmCIF birebir), `Style::shows_orders` (ball and stick + cartoon'un ligandları): ince çubuklar (×0,6, merkezler 3
  yarıçap arayla) üçüncü bir komşunun düzleminde, yoksa herhangi dik yönde. `together.rs`: birkaç yapı tek sistem (`Trajectory::structures`: ad + atom aralığı); bağ, hidrojen bağı, zincir, yüzey iki
  yapıyı birleştirmez, adı aynı olan zincirler `chain_of` ile ayrılır. `superpose.rs`: en iyi hizalanan zincir çifti (BLOSUM62),
  Horn'un dördeyleri, 2 Å'dan uzak çiftler matchmaker'ın hızıyla atılır; ölçüt: numpy SVD ile son basamağa kadar aynı (4AKE/1AKE
  112/214 çiftte 1,083 Å, 1HHO/4HHB). `lay_by` (M seçiliyken, `superpose by SEÇİM`): seçilenler duran yapıda aranır, yoksa yatırılanda; zincirler
  adlarıyla değil, ilki yatırılınca en yakına gelen benzerine eşlenir (dimerin cebi); ligandda ve üçten az kalıntıda aynı adlı atomlar. Neye göre:
  `superpose::By`. Ölçüt: `--example laid`, 25 çift numpy ile 1e-6 Å, dokuzu PyMOL ile. `displaced.rs`: her kalıntının ilk yapıdaki benzerinden uzaklığı (`Like`; zincirler dizi benzerliğiyle, eşit benzerler yakınlıkla eşlenir), `Trajectory::displaced` (`fit` gibi yalnız görünüm doldurur: `view/displaced.rs`), `Colouring::Displacement`, `displacements`; renk 0–5 Å, her çiftte aynı; gizmol'ün kendi hesapladığı renkler değişince `View::worked_out` artar (dizi, anahtar, yüzey ona bakar); ölçüt `--example displaced`, numpy, 3093 kalıntı. `contact_map.rs`: hangi kalıntı hangisine değiyor (hidrojensiz en yakın atomlar ≤ 4,5 Å; zincirde üçten yakın olanlar sayılmaz), iki yapıda ne ayrı (`Like` çiftleriyle; ötekinde 5,5 Å'dan uzak olmalı); panel `app/src/touching.rs`, kalıntı çiftli karelerin ortağı `pairs.rs` (`trust.rs` de onu kullanır), `contact-map`, tablo `touching`; ölçüt `--example touching`, gemmi + scipy, 61.767 çift. `morph.rs`: bir yapıdan ötekine ara kareler (`Way`, `morph into DOSYA [with N steps]`; menüden `show_morph` dosyayı yazıp açar, ayrı bir kaynak türü yok: oturum, film, betik olduğu gibi çalışır); her atomun çevresi döner (as-rigid-as-possible), sonra uzaklıklar iki yapınınkinin arasına getirilir (elastik ağ, majorizasyon); yarım tura yakın dönenler komşularıyla aynı yönden (`go_one_way_round`: yoksa yan zincir uçları ortada sıçrar); adı ters yazılmış Phe/Tyr/Asp/Glu uçları çevrilmez. Ölçüt `--example morphed`, gemmi. `sugars.rs`: hangi kalıntı hangi şeker (`Polymer::sugars`) ve SNFG simgesinin katısı (`Style::Symbols`, Ctrl+4; `Plan::symbols`, `Plan::cartoon` onu şeritlerin örgüsüne, sahipleri monomerlerden sonra, şeker başına iki: rengi ve beyazı); adlar `sugars/names.txt`, `packaging/sugars.py` wwPDB'nin bileşen sözlüğünden (CC0) yazar, CHARMM36 ile GLYCAM06'nın adları kodda ve ancak bileşimi tutarsa; halkası bütün olmayan ya da simgesi olmayan top-çubuk kalır, sülfat ve fosfat atom olarak çizilir; renk hep SNFG'nin (başka renk başka şeker demektir), bağ çubukları parçanın renginde; `sugar` seçimi; ölçüt `--example sugared`, Mol* 5.14.0 (npm, penceresiz), 31 girdide 490 şeker. `contacts.rs` (`Role::Joined`, X): hidrojen bağı
  (Baker–Hubbard), tuz köprüsü, hidrofobik temas; X'in ikinci basışında ayrıca π istifi, katyon–π (`contacts/rings.rs`; halkalar `chemistry/rings.rs`: 5–6 atom, hepsi çift bağa ortak),
  halojen bağı (florsuz), su köprüsü (`contacts/water.rs`), PLIP'in ölçüleriyle; halka ve yük bir `Group`, çizgi ortasından (`Contact::ends`). Ölçüt: `--example contacts` ile PLIP 3.0.1, 61 girdi; koşunun yüzde kaçında olduğu `contacts/shares.rs` (`Shares`: kalıntı çifti başına, bütün sular bir; Ctrl+X, `view/sharing.rs` kendi iş parçacığında, `measuring.rs`'in `Course`'uyla sayar; resme koşunun kendisi `Given` ile gider), ölçüt numpy: 123/123 çift; ekrandaki karede her seferinde yeniden bulunur. `chemistry.rs` hangi atomun verip
  aldığını bağ derecelerinden çıkarır, dosyada yoksa hidrojeni yerleştirir. Bağımsız ölçüt: hidrojenli adk_oplsaa.gro'da düz
  hesapla 186/186, hidrojenleri silinince 177'si. `map.rs`: ızgaradaki sayılar (yoğunluk, orbital, potansiyel) ve bir seviyedeki yüzeyi ya da çizgileri; ağı `net.rs` kurar
  (moleküler yüzeyle ortak). `conformations.rs`: birkaç konformasyonlu kalıntılar; ilki ya da (0, `--all-conformations`) hepsi okunur. Farklı harfli iki atom hiç
  birlikte değildir (`Together::are`): bağ, temas yok. Zincir, yüzey ve şerit ilkinden. Bağımsız ölçüt: 24 gerçek girdide hepsi birden okununca bağlar, dereceler ve temaslar
  her konformasyonun tek başına okunmuşlarının birleşimiyle aynı. `Kind` sayıların ne olduğunu söyler; fark haritası olması gösterim işidir (`contour.rs`, `Contour::both`, dosya adından tahmin). Kristalin haritası birim
  hücreyle yinelenir, dosyadaki simetriyle bütün hücreye doldurulur; seviyesi σ, ötekilerin dosyanın kendi birimi. Bağımsız ölçüt (1IEP): yoğunluk atomlarda ort. 2,06 σ, aynı yerler
  kaydırılınca 0,00. Yüzey potansiyele göre (`Colouring::Potential`, `colour::by_potential`): atomun değil yerin rengi, yüzeyin 1,4 Å dışında; bağımsız ölçüt
  (krambin, APBS): PQR yüklerinin Coulomb toplamıyla r = 0,97, eksenler yer değiştirince 0,05. `map_fit.rs`: modelin haritaya oturması (Q-score; çanın genişliği 0,4 Å: makalenin 0,6'sı değil, EMDB'nin bugünkü hâli), `Trajectory::fit` (`Values`, yalnız görünüm doldurur: `view/fit.rs`'in `Fitting`'i, kendi iş parçacığında, atomlar, kare ya da harita değişince; bitene dek ekrandaki çizim kalır), `Colouring::QScore`, `q-scores`; harita listedeki ilk ölçülmüş yoğunluk (`Mapped::density`, fark haritası değil); ölçüt `--example fitted`, EMDB'nin kendi JSON'uyla 6028 kalıntının 6017'si aynı (wwPDB raporları ayrı hesap: onlarda EMDB'den de ayrılan kalıntılar var). `aligned_error.rs`: AlphaFold'un öngörülen hizalama hatası (PAE); satır yatıran kalıntı, sütun kayan; veri tabanının, ColabFold'un, AlphaFold 3'ün JSON'u (`fit` kalıntıları bulur, `beside` dosyanın yapının yanındaki adını); uygulamada `trust.rs` paneli, `view/trust.rs` (`Trust`; `plotted` gibi pencerenin, oturumda yok), kare motorun `Sprite`'ı (`trust::ready` onu çizere yükletir, `SpriteImageWrites` yazar); `Entry::AlignedError`'ın adı yazılamaz, yalnız `pae` ister; ölçüt `--example aligned`, numpy ve gerçek bir ColabFold ikilisi. `ramachandran.rs`: omurganın φ/ψ'si ve MolProbity'nin kararı (`bends`, `Kind`, `Verdict`); altı ızgara `ramachandran/top8000.bin.gz`, `packaging/ramachandran.py` Top8000'den yazar (CC BY 4.0: bildirimi `packaging/licences/top8000.txt`, `licences.py`'nin `DATA`'sı); cis Pro |ω| < 90° (MolProbity'nin bugünkü sınırı); ölçüt `--example bent`, wwPDB doğrulama raporlarıyla 193.575 kalıntının 62'si ayrı, hepsinin nedeni belli; panel `app/src/bends.rs`, `trust.rs` ile ortak kısmı `square.rs`'te, köşede ikisinden biri durur. `rotamers.rs`: yan zincirlerin χ açıları, payı, kararı ve rotamerin adı (`side_chains`, `KINDS`; on yedi ızgara `rotamers/top8000.bin.gz`, `packaging/rotamers.py` yazar, sayılar kayıpsız: her pay bir tam sayının katı; adların aralıkları `rotamers/names.txt`, cctbx'ten, bildirimi `packaging/licences/cctbx.txt`); aynı panel (`bends.rs`, `Angles`), tablo `side-chains`; ölçüt `--example turned`, aynı raporlarla 166.047 kalıntı, kararların 57'si ayrı, hepsinin nedeni belli (raporlar aynı numaralı, araya eklenmiş kalıntılara ilkinin kararını yazar). `clusters.rs`: koşunun kümeleri (`Comparing` her iki kareyi karşılaştırır, RMSD'yi Horn matrisinin en büyük özdeğerinden Newton'la bulur; `Distances::clusters` GROMACS'ın `gromos`'u, kaynağındaki gibi: önceki kümeye girmiş kare de merkez olabilir; en çok 4000 kare, uzun koşudan eşit aralıkla); uzaklık verilmezse en küçüğü: beş küme koşunun onda dokuzunu tutsun; panel `app/src/clusters.rs`, ölçüm `measuring.rs`'in `Alike`'ı; ölçüt `--example clustered`, `gmx cluster` 2026.3, 14 eşik: büyük kümeler ve orta kareler aynı, fark yalnız eşit sayıda komşusu olanların hangisinin önce seçildiği. `density.rs`: bir koşu boyunca atomların nerede olduğu (`Counts`: hücre hücre sayım, 8'lik bloklar hâlinde seyrek, kareler hangi sırayla gelirse gelsin; hücrenin ortası orijinde, MDAnalysis'in ızgarası gibi; `counted` hidrojensiz atomlar ve boncuklar, hepsi suyun oksijeniyse `is_water`; `map` → `Kind::Presence`, Å³ başına ortalama atom; seviye dosyanın birimiyle sorulur ve yazılır, suyunkinin yanında `WATER`'ın kaç katı olduğu: `0.2 per Å³ (6.01 × bulk)`, anahtarda yalnız katı), `formats/dx.rs` yazar (`write`: ilk yorum satırı ne olduğunu söyler, okurken oradan tanınır; MDAnalysis'in yazdığı eksi sayısız yoğunluk `Kind::Volume`); komut `density SEÇİM into DOSYA.dx [with cells of N]`, menüden `show_density` dosyayı yazıp yapının yanında açar (morph gibi: ayrı bir kaynak türü yok, harita bir dosyadır); uygulamada `Writing::start_density` (`writing.rs`; `measuring::counted` ile, ne kadar ilerlediğini `Writing::doing` HUD'a söyler), çizilen kareleri sayar (`self.trajectory`: bütünlenmiş ve yatırılmış), yatırılmamışsa ya da bütün değilse sonunda söyler; ölçüt `--example dense`, MDAnalysis'in `DensityAnalysis`'i ile hücre hücre aynı (iki koşu, 680.625 atom), pencerenin saydığı MDAnalysis + numpy ile 494.190 oksijenin 3'ü dışında (suyun görüntüsü molekülün ortasıyla seçilir, oksijeniyle değil). `delaunay.rs` + `pockets.rs`: cepler ve boşluklar, fpocket 4.2'nin tanımıyla (kaynağından okundu: `~/.cache/gizmol-try/fpocket-src`): Delaunay üçgenlemesi Bowyer–Watson, testleri tam sayılarla kesin (`orient`, `in_sphere`: önce f64 süzgeci, kararsızsa i128; noktalar 2⁻¹⁶ Å'luk ızgarada, yerine göre ±2 adım kaydırılmış, dört uzak köşe sonlu: yarıçapı küçük küreler için fark etmez), kürelerin ortası ve yarıçapı atomların gerçek yerlerinden; alfa küresi 3,4–6,2 Å, B etmeni süzgeci (pLDDT'de yok), 4,7 Å'dan büyük ve dört atomunun ortasından 1 Å'dan uzak olan atılır, ortaları ≤ 2,4 Å olanlar tek cep (`gathered`), 15'ten az küre ya da ortalama uzaklık < 0,7 Å cep değil, hacim yarıçapı 1,6 Å küçültülmüş kürelerin birleşimi (`volume`: 0,1 Å'luk sütunlarda uzunlukların birleşimi), sıra hacme göre (fpocket'in puanı yok); `is_closed` fpocket'te yok: Voronoi kenarları boyunca atom ortalarından 3 Å uzak kalan bir topun dışarı yolu (`ways_out`: yüz Gabriel ise yüzün çevrel yarıçapı, değilse iki kürenin küçüğü). Sahnede `Role::Pockets` (`pockets SEÇİM`, `Scene::hollow`, `Plan::hollowed`: son açık parçanın atomları), `view/rooms.rs` bulur ve saklar (anahtar: yükleme + kare + atomlar; `redraw` içinde, eşzamanlı), `Drawing::show_rooms` her alfa küresine cebinin renginde bir top çizer (yarıçap − 1,6), tıklama `Pointed::Pocket` → çevresindeki kalıntılar seçilir; tablo `pocket-list`; koşu boyunca `pocket-density SEÇİM into DOSYA.dx` (`Counts::count_rooms`, `pockets::room`: kürelerin içindeki hücreler, kare başına bir kez; `Kind::Room`, karelerin yüzdesi; `density` ile aynı `Writing::start_density`). Ölçüt `--example pocketed`: fpocket 4.2.5'in kendisi (`~/.cache/gizmol-try/fpocket-src/bin/fpocket`, kaynaktan `make fpocket`; gizmol'ün yazdığı PDB'lerle) 17 girdide 517 cebin hepsini bulur, 514'ü aynı kürelerden ve aynı atomlardan, hacimler ortalamada %0,01, standart sapma %0,8 (onun Monte Carlo'su); cebe girmeyen küreler scipy'nin qhull'u ile: 33.724'ün 33.720'si aynı; kapalılık ızgara taşmasıyla (gizmol'ün kapalı dediği her küreyi ızgara da kapalı bulur). Kalıntı içi uzaklığı 2,2 Å'dan büyük sentetik atomlar boncuk sayılır ve cebi olmaz: öz-testin tüplerinde her atom kendi kalıntısıdır. `gyration.rs`: dönme yarıçapı (`weighed`: elementin standart ağırlığı, boncukta boyunun kütlesi, kütlesiz site sayılmaz; `radius`; `followed_in`), `Measuring::weigh` ile RMSD'yle aynı okumada; V panelinde kare grafiğinin yanındaki düğme onu RMSD'nin yerine çizer (`Plot::compact`, ekseni sıfırdan değil değerlerin çevresinden: `about`), ölçülen kalıntıların bütün atomlarıyla (`measuring::weighed_with`); tablo `follow-gyration SEÇİM`; ölçüt `gmx gyrate` 2026.3 ve MDAnalysis, iki koşuda 2172 kare, 6·10⁻⁵ Å içinde. Koşu boyunca sarmal ve iplikler: `secondary::followed_in` her karenin konumlarından (dosyanın HELIX kaydına bakmaz; `hydrogen_bonds_at`/`trace_at`), tablo `follow-secondary` (`tables::folds`: kare başına sayılar ve H/E/- harfleri), panel `app/src/folds.rs` (`secondary SEÇİM`, `--secondary`; `square.rs`'in beşinci karesi: `PANELS` tuval sayısıdır, yeni kare paneli eklenince artmalı, yoksa resmi boş kalır; kareler boyunca, amino asitler aşağı, sütun renkleri karelerinin payıyla karışır: `Folds::picture`), ölçümü `measuring::Folded`; `View::folded` pencerenin, oturumda yok; ölçüt `gmx dssp -hmode dssp` 2026.3: iki koşuda 99.912 amino asidin 10'u dışında aynı. Temasların süresi (`Shares::lasting`, `Lasting`): her temasın hangi karelerde olduğu bit bit tutulur (`when`), ardışık kareler bir kurulmadır; `follow-contacts` tablosunda `times formed`, `lasts`, `longest` sütunları, kareler zamanda eşit aralıklıysa ps, değilse kare; ölçüt numpy (`~/.cache/gizmol-try/lasting_check.py`, kutunun karşısındaki görüntüyle), iki koşuda 52 kalıntı çiftinin hepsi. Ana hareketler (`modes.rs`, PCA): `Gathering` kareleri bir `Fit` ile yatırıp toplar (en çok 24 milyon sayı, fazlası eşit aralıklı kareler), `done` ilk on bileşeni kovaryans matrisini kurmadan bulur (altuzay yinelemesi + Rayleigh–Ritz, küçük kare Jacobi ile; varyans kare − 1'e bölünür: numpy/MDAnalysis gibi, GROMACS kareye böler), `Modes::swing` bir hareket boyunca koşunun kendi karelerini sıralar (uydurma konum yok), `modes::arrows` okların örgüsü; uygulamada `measuring::Moved`, panel `app/src/motions.rs` (`pca SEÇİM [with mode N]`, `--pca`; karelerin ilk iki hareket boyunca dağılımı, liste, *play it*), `view/modes.rs` (`Swayed`, `Arrows`: `Drawing::show_arrows` ayrı bir örgü; `View::swing` → `Writing::start_swing`, morph gibi dosyayı yazıp açar), tablolar `modes`, `follow-modes`, komut `mode N of SEÇİM into DOSYA`; `View::moved` pencerenin, oturumda yok; ölçüt numpy (`~/.cache/gizmol-try/pca_check.py`) ve `gmx covar`: iki koşuda ilk on varyans ve ilk beş boyunca kareler tabloların son basamağına kadar aynı. `interface.rs`: iki parçanın arayüzü (`Interface::of`: her parçanın tek başına alanı eksi ötekinin yanındaki alanı = gömülen; alan ikisinin toplamının yarısı, PISA'nın tanımı; su hiçbir parçanın değil; kalıntı, bir şeyi gömülüyse arayüzdedir — Shrake–Rupley noktaları iki hesapta aynı olduğundan fark ya sıfır ya bir nokta), komut `interface SEÇİM with SEÇİM` (yanıtlar ve kalıntılarını seçer), tablo `interface-residues`; ölçüt PDBePISA (`https://www.ebi.ac.uk/pdbe/api/pisa/interfaces/KİMLİK/1`, `~/.cache/gizmol-try/pisa_check.py`): 8 girdinin 18 arayüzünde alan ortalama %0,6 küçük, en çok %4,2 ayrı (yarıçaplar ayrı). Arayüzden geçenler: `Interface::crossing` (bir parçanın atomlarıyla ötekininkiler arasındaki temaslar: `Joining`, iki parçanın dışındaki her atom `hidden`), `interface::counted` yanıta eklenir, tablo `interface-contacts`; PISA atom çifti ve yalnız uzaklıkla sayar, gizmol Baker–Hubbard ve gruplarla: kalıntı çifti düzeyinde 142 ortak, 36 yalnız PISA'da (20'si 3,5 Å'dan uzun), 18 yalnız gizmol'de. Hepsi birden: `interface::chains` (polimerin zincirleri: aynı yapı + zincir adındaki amino asit ve nükleotitler, bağlı ligandsız), `between_all` (atomları 7,6 Å'dan yakın olan zincir çiftleri, alanı büyükten küçüğe; `Between` kısa özet), panel `app/src/interfaces.rs` (`interfaces on/off`, `--interfaces`; zincir × zincir karesi + ilk beşi, tıklama `select_with`; kendi iş parçacığında, anahtar yükleme + kare; `View::interfaces` pencerenin), tablo `interface-list SEÇİM`; 4HHB, 1CHO, 1A0S'te çiftler PISA'nınkilerle aynı. Yeni kare paneli: `square::PANELS` 7. `notes.rs`: adlar (`Role::Named`, listede bir parça; yalnız çizilen adlandırılır, en çok 500) ve kalan ölçümler
  (`Scene::measures`; atomlar numarayla değil seçimle tutulur, `select::of_atom`, dosya yeniden okununca da bulunsun diye);
  `Spread` yazıları birbirinden kaçırır, dönerken yer değiştirmesinler diye son yerlerini korur. `writing.rs` + `writing/` (`write SEÇİM into DOSYA`, Ctrl+E): atomlar, çizildikleri yerde, PDB ya da mmCIF olarak; ikisinin ortak hazırlığı `List`: adı aynı
  zincirler ayrılır, adsız atomlar adlandırılır, bağ yalnız başkasının bilemeyeceği yerde (PDB'de CONECT; mmCIF'te kalıntı türünün bağları `_chem_comp_bond`'a, bir kalıntının kendine
  özgü bağı `_struct_conn`'a). PDB'ye sığmayan reddedilir. `solid.rs` (`export DOSYA.glb|.stl`; uygulamada `modelling.rs` penceredekinden bağımsız kurar): çizilenin üçgenleri, 1 birim = 1 Å, parça başına bir nesne; bağın iki yarısı tek kapalı çubuktur (ortada sırt sırta iki yüz yazıcıya hatadır), top ayrıntısı sayıya göre, 12 milyon üçgenden çoğu reddedilir; ölçüt: Khronos'un glTF denetleyicisi, trimesh, Blender. Kristalin hücresi yazılmaz: uzay grubu saklanmıyor. Ölçüt: `--example rewritten` (113 gerçek dosya, yazıp geri okuyunca atom, bağ ve
  derece aynı) ve gemmi, Biopython, PyMOL. `vector.rs` ortak vektör işlemleri, `samples.rs`. `formats::read` `.gz`'yi açar (flate2, saf Rust; Gizmo'da zaten vardı).
- `app/` (`gizmol`): `view.rs` durum ve kare döngüsü (yöntemleri konularına göre `view/`'da: `sessions`, `system`, `files`, `selection`, `lists`, `actions`, `pose`, `drawn`, `eye`, `commands`…), `models.rs` gösterilen yapılar (`Model`: izlenen dosyası, birimi, nereye
  yatırıldığı; `Models::system` hepsini tek `Trajectory` yapar; adlar burada tekilleşir, kapatınca değişmesin diye), `outline.rs` kutunun çizgileri (U; J `Model::whole`; bellekteki bir model — resim için alınan kopya — olduğu gibi kalır; G `Model::onto`: `moving` bütünlenmiş, `drawn` bir de yatırılmış hâli), `plots.rs` V'nin iki grafiği
  (arayüzde çizgi yok: her piksel sütunu bir kutu; `View::plotted` neyin ölçüldüğü), `measuring.rs` onların ölçümü (kendi iş parçacığında, işlemcinin dörtte
  biriyle, oynatılırken sekizde biriyle: bu dizüstünde 6+ iş parçacığı dolunca saat 4,7'den 0,95 GHz'e düşüyor, hepsiyle ölçmek daha yavaş), `timeline.rs`
  alttaki zaman çizgisi (koşu varsa hep görünür; sıra alttan: o, dizi, grafikler: `widgets::raise`), `pace.rs` oynatma (`Playback`: gösterilen kare, oynuyor mu, hız; kare yalnız onun yöntemleriyle değişir, hep koşunun bir karesidir) ve hangi kare sırada (↑/↓, saniyede 1–5000), `draw.rs` şekiller → varlıklar, şerit ve yüzey (iki ayrı varlık;
  yüzeyin malzemesi 6'da saydam + `with_single_layer`: yalnız en yakın katman) → `MeshData::changing`
  (analizsiz: 1AON'da açılışa 0,55 s kazandırıyor), `still.rs` resimler (pencere açmadan PNG, `GpuFrames`: `--image` ve P; P
  `View::snapshot` ile ilk kare + gösterilen kare ve `Pose`'u kendi iş parçacığına alır, pencere donmaz), `open.rs` (O:
  `rfd` dosya diyaloğu ayrı iş parçacığında; macOS'ta rfd ana iş parçacığına taşır; açmanın kendisi `View::open`, öz-test
  onu diyalogsuz sınar. Sürükle-bırak yok: winit 0.30 Wayland'de `DroppedFile` vermiyor), `sequence.rs` dizi paneli (S;
  `gizmo::ui`: kök + sekme satırı + `Scroll`/`ClipContent`'li harf şeridi, her harf sabit boyutlu bir `ButtonBundle`; yalnız
  pencerede ve öz-testte kurulur — `UiPlugin` + `sequence::setup` — resimlerde yok. 3B girişini korurken
  `pointer_over_ui` değil panelin kök kutusu (`covers`): motorunki kırpmayı saymıyor, şeritten kaydırılıp çıkan harfler
  molekülün üstünü kapatırdı. UI'nin `BackgroundColor`'ı ve `Text` rengi doğrusal: sRGB'ler `draw::translucent`/`opaque`'tan
  geçer; `View::loaded` yükleme sayacı paneli tetikler), `parts.rs` sağdaki liste: yapılar, sonra çizilenler (L; birden çok yapı ya da parça varken kendiliğinden
  açılır; satır seçiliyken biçim tuşları o parçayı yerinde değiştirir: `Selected::part`), `maps.rs` + `view/maps.rs` + `contours.rs` + `parts/maps.rs` haritalar: dosyaları, hangileri nasıl gösteriliyor, varlıkları (`redraw`'dan ayrı; yenisi kendi iş parçacığında hazır olana dek eskisi durur ki sürüklenen seviye izlensin), listedeki satırı; yalnız haritadan oluşan görünüm atomsuz bir yapıdır, `widgets.rs` çubuğun ve listenin
  ortak kutuları, `selected.rs` seçili olan
  (tıklanan atomların kalıntıları, ya da sözle/Ctrl'le/dizide sürüklemeyle söylenen: hep bir `Selection`) ve noktalarının
  yeri; tıklanan atomlar ve çift tıklama da `Selected`'da (`click`, `say_only`: söyleneni seç, tıklananları bırak), `marks.rs` tıklanan atomların haleleri (her şeyin üstünde) ve numaraları, seçilenlerin noktaları, `notes.rs` molekülün üstündeki yazılar ve kesik çizgiler (resimlerde de var: `View::letters` boyu,
  `View::inked_for` saydam resmin mürekkebi), `history.rs` geri alma ve yeniden yapma: `View::state` her kare öncekiyle
  karşılaştırılır, çizilen değiştiyse adımdır, yani yeni bir özelliğin burada bir şey yapması gerekmez (kapanan dosyanın
  yalnız yolu tutulur, geri gelirken yeniden okunur; her yerine açılan bir belge, `view/documents.rs`: numarası, oturum dosyası, açılırken kameranın yeri), `session.rs` aynı durum TOML dosyası olarak
  (`serde` ile okunur, sırası ve açıklamaları belli olsun diye elle yazılır; kamera sayıları bire bir, resim piksel piksel aynı:
  `still.rs`'teki `a_session_is_drawn_as_it_was`; yeni bir anahtar ya da başka anlam `VERSION`'ı artırır), `controls.rs` yapılabilenler, tuşları ve menüleri tek tabloda, `menu.rs`
  üstteki çubuk (menüler + kimlik ve seçim alanları; yazılırken tuşlar çalışmaz), `fetch.rs` kimlikle açma (PDB, AlphaFold, haritalar: `Entry::is_map` — PDBe'nin `1iep-density`/`1iep-differences`'ı, EMDB'nin `EMD-11638`'i (wwPDB'nin sunucusundan; yazarların seviyesi yanındaki `.json`'da, `advised_level`); boyu önce sorulur: `Sizing`, 30 MB'tan büyüğü pencerede iki kez istenir (`Errands::ask_for`), komut sormaz; hangi harita: `maps_of`, dosyanın söylediği `Trajectory::archived`'dan; ölçüt `--example mapped`, gemmi ile 22 harita; önce BinaryCIF, yoksa metin: dosyanın adı indikten sonra belli olur, `found`), `hud.rs`, `view/pointer.rs` (fare molekülün üstünde: sürükleme, tıklama, tekerlek; `Gesture` basış bir panelde mi başladı, ne kadar gitti), `view/eye.rs` (`Eye`: kamera ve lamba varlıkları, döndüğü nokta, bütün görünümün çerçevesi, kırpma düzlemleri; tuşla yönlendirme, `aim`), `orbit.rs` (kamera; `eye_for` molekülü pencerenin
  panellerden, çerçeveden ve anahtardan kalan yerinin ortasına alır),
  `selftest.rs` (`--test`, 180 denetim; `selftest.rs` ilk dosyayı, ortak yardımcıları ve sırayı tutar, her konu `selftest/` altında kendi dosyasının `check`'i: `protein.rs`, `dna.rs`, `sequence_panel.rs`, `menus.rs`, `surface.rs`, `several.rs`…; tıklamayı `world_to_screen` + fare konumuyla yapar; sondan önceki yedisi
  krambin, son dördü 1BNA'da başlar (H; sonra krambini PDB'den, ardından mmCIF'ten açar: ikisinde de 62 ikili bağ), sonra üçü dizi paneli (`UiPlugin`'li kendi
  `HeadlessFrames`'inde, harflere düğüm merkezinden tıklar), son altısı yüzey (kameraya en yakın köşesine tıklar), her biri kendi görünümünde; P denetimi GPU yoksa hata metnini kabul eder).
- Renk doğruluğu (`app/src/background.rs`): ton eğrisi kapalı (`TonemapCurve::None`), parıltı, kenar karartması, gren ve
  güneş huzmesi yok; ışığa bakan yüzey paletteki renginde, beyaz zemin tam 255. Saydam resim aynı karenin siyah ve
  beyazdaki farkından (`cut_out`): `SETTLE` TAA'nın sekizli turunun katı olmalı, yoksa iki resim aynı karede değildir.
- Işık, çizgiler, uzağın solması (`app/src/finish.rs`; 9, 7, 8): `finish::set` her kareden önce motorun ayarlarını
  görünümden kurar (pencerede `RenderWorld::with_settings`, resimde `GpuFrames::with_settings`). Yumuşak ışığın derinliği
  motorun değil çekirdeğin işi (`core/src/sky.rs`: çizilenin 16–32 eksenden derinlik haritası): her topun, çubuğun ve
  köşenin rengi onunla çarpılır, bu yüzden ışık değişince yeniden çizilir (`Placed::light`). Yüzeyi yalnız kendi atomları
  gölgeler; yarı saydam yüzey kimseyi gölgelemez. Düz ışıkta renk paletinkidir; koyu kanallar G-buffer'ın 8 bitinde birkaç
  basamak oynar (13 → 6). Çizgi siyahtır, siyah zeminde yalnız üst üste binenleri ayırır.
- Resmin boyutu ve renk anahtarı (Ctrl+P, Ctrl+K): `core/src/paper.rs` milimetre ve dpi'yi piksele çevirir,
  `core/src/key.rs` çizim planından anahtarın satırlarını çıkarır (yalnız çizilenler). Pencerede resmin yeri
  `app/src/page.rs`'te tek yapıdır (`Room`: çerçeve, yazı ve çizgi ölçeği, anahtardan kalan yerde molekül), kamera
  `Orbit::eye_for(Room::place)` ile oraya bakar. PNG'yi `still::save` `png` crate'iyle yazar, çözünürlük (pHYs) için.
  Arayüzde çocuğu olan bir düğümü `world.despawn` ile silme, çocukları sol üst köşede kalır: `despawn_recursive`.
- Saklanan görünümler ve filmler (Ctrl+D, Tab, `--film`): `tour.rs` görünüm (`Stop`: bütün `Pose`) ve aralarındaki yol
  (`Tour`), `view/tour.rs` onları pencerede yürütür, `film.rs` aynı yolu penceresiz resim resim çizer (resim başına
  motorun 8 karesi: TAA'nın bir turu), `video.rs` her saniyeyi ayrı iş parçacığında H.264'e kodlar, `mp4.rs` kabını yazar.
  Kodlayıcı `rusty_h264-encoder`, sürümü sabit (`=`): genç bir crate; yükseltince `video.rs`'in ffmpeg'li testini çalıştır
  (ffmpeg yoksa test sessizce geçer). Paketinde lisans metni yok, `packaging/licences/` ve `licences.py` verir.
- Komutlar ve betikler (`--run`, `--no-window`, `--pipe`): `command.rs` dilin tek tablosu (`command/table.rs`'in `WORDS`'ü + her `Action`'ın
  `Action::command`'ı; kelimeden sonrası `command/reading.rs`'te okunur, `command/writing.rs`'te yazılır); `Display` yazdığını `read` aynen geri okur (testi var), çünkü betik kaydı buna dayanır.
  `view/commands.rs` yapar (`View::run`), `script.rs` sırayla yürütür: resim, film, indirme, tablo ya da görünüme gidiş
  sürerken (`View::is_busy`; `view/errands.rs`'in `Errands`'ı: dosya diyaloğu, indirme, resim, film, tablo, atom dosyası, her birinden bir tane, ve sonuncunun nasıl bittiği) sonraki satır bekler. Görünümün işlevleri yapamadığını `Result` ile söyler; HUD'a yazan
  `act`/`perform`. Sorulanın yanıtı (`Said::Answer`) stdout'a, yapılan (`Said::Note`) stderr'e gider. Pencere yokken
  `View::update` çalışmaz, `View::go_on` yeter; yazı tipi `FontId::UNRESOLVED`. Bir betiğin dosya adları betiğin kendi
  klasöründen, `run -` ile komut satırına (Enter, `prompt.rs`) yazılanlar gizmol'un başladığı klasörden görülür.
- Python paketi (`python/`): tek modül, bağımlılıksız; `gizmol --pipe`'ı sürer. Komutlar `help`'ten okunur, yeni bir komut
  kendiliğinden yöntem olur. Testi `GIZMOL=target/release/gizmol python3 -m unittest discover -s python/tests`.
  PyPI'de program içinde (maturin `bindings = "bin"`): pip onu betiklerin yerine koyar, `program()` önce orada arar.
- Betik kaydı (`record.rs`): tuşları değil durumları yazar. Resim, film, tablo ve oturum kaydı o anki durumu (`Moment`)
  saklar; `Replay` kendi aynasını komut komut oraya götürür, bu yüzden denenip geri alınan betikte yoktur.
  Söylenemeyen `miss` ile betiğin başına yazılır. `selftest/record.rs` rastgele 60 betiği yapar, kaydeder, yeniden
  yapar ve durumları karşılaştırır (`GIZMOL_SCRIPTS=10000` o kadarını): durumu değiştiren yeni bir şey eklersen `LINES`'a da ekle.
- `Trajectory::confidence` yalnız dosya pLDDT olduğunu söylüyorsa doğrudur (başlık ya da `_ma_qa_metric`): B ile güvenin
  renk yönü ters, sayılardan tahmin edilmez.
- Biyolojik birim (`core/src/assembly.rs`): okuyucular `Trajectory::assemblies`'e atom aralığı + işlem yazar (mmCIF'te
  zincir `label_asym_id`, PDB'de yazarlarınki), `assembled(k)` kopyalanmış sistemi verir; `copied` her atomun dosyadaki
  sırası (`#` numarası ondan). Pencere dosyanın ilk birimiyle açılır; `Model::file` dosyanın kendisi, `Model::make`
  seçer, `View::load` çizileni alır. Anlaşılmayan birim hiç listelenmez (yarım molekül bütün sanılmasın). Bağımsız
  ölçüt: wwPDB'nin `XXXX-assembly1.cif`'leri (1HHO, 1STM, 2BFU, 4V4G: atom atom aynı).
- Kristal komşuları (`core/src/crystal.rs`, Ctrl+B, `neighbours within 5 of SEÇİM`): okuyucular uzay grubunu `Trajectory::crystal`'a
  yazar (`Crystal`: adı ve işlemleri; `crystal/groups.txt` gemmi'nin tablosundan, grubu doğuran en az işlem, kalanını `made_by`),
  `with_neighbours` gösterilen parçaların yanına her zincirin bütün kopyasını koyar (`Trajectory::neighbours`: atom aralığı + işlem;
  seçim dilinde `neighbours`); eksen üstündeki atom (kendi kopyası 0,5 Å'dan yakın) bir kez. Uygulamada tek ayar hepsinindir
  (`Arranged::around`), montajdan sonra `Model::make`'te yapılır; kamera yerinde kalır. `SCALE`/`_atom_sites` hücrenin alışılmış eksenlerini
  söylemiyorsa reddedilir. Bağımsız ölçüt: `--example neighbours` ile gemmi'nin işlemleri ve hücresi, 1183 dosya, 31 milyon atom, hepsi aynı.
- Kişinin kendi değerleri (`core/src/values.rs`, `values TABLO column AD from ALT to ÜST`, `--values`): tablo kalıntı numarası, varsa zincir ve
  yapı sütunlarından okunur; gizmol'ün kendi RMSF ve alan tabloları da. Değerler `Trajectory::values`'ta (atom başına; yoksa NaN), sistem her
  kurulduğunda `Models::system`'de yeniden eşlenir; kopya zincir, kopyası olduğunun değerini alır (`copied`). Komut seçileni ya da her şeyi
  onlarla da boyar (`record.rs` bunu bilir). Değeri olmayan kalıntı sarı (`UNKNOWN`): kırmızıyı yeşilden ayırmayan göze her gri, ölçeğin
  kırmızılarından biridir (`sight.rs` denetler).
- Birkaç kare birden (`core/src/ensemble.rs`, Ctrl+G, `frames 1-1000 by 50`): `Trajectory::ensemble` her kareyi `together`'ın bir yapısı yapar
  (`Structure::run` koşunun adı: `structure 2k39` hepsini seçer), bu yüzden bağ, temas, yüzey iki kareyi birleştirmez. Sistemdeki yapı sırası
  artık modelin sırası değildir: `Models::model_of`, `start_of`. `Model::posed` kare kare hâli (yatırma ona bakar), `drawn` çizilen; tek ayar hepsinindir
  (`Arranged::ensemble`). Kareler birdenken koşu tek karedir: oynatma, grafik, yüzde yok (`View::no_run` söyler).
- Motor GitHub'dan, `Cargo.toml`'da üç yerde (motor, yamalı wgpu-hal ve naga) yazan Gizmo sürümünden (`tag`). gizmol'ün sürümleri arasında gizmol için
  motorda yapılan bir değişiklik sürüm beklemez: Gizmo'nun `main`'ine push edilir, `rev` o commit olur (sahibin kararı,
  2026-12-11). gizmol'ün bir sürümü ise Gizmo'nun bir sürümüne bağlıdır, gerekirse önce Gizmo çıkar (sahibin kararı,
  2026-12-13, bir incelemenin ardından); Gizmo'nun sürümünden önce GPU testleri bu makinede (CI'da GPU yok). Yanındaki `../Gizmo` ile birlikte geliştirmek için
  `cargo build --config .cargo/local-gizmo.toml`; bu Cargo.lock'u değiştirir, o değişikliği commit etme. Motorun çizimini
  değiştiren bir commit Mac'te (sanal makinenin Apple GPU'su) ve Windows'ta (WARP) `gizmo-on-mac-and-windows.yml` ile
  sınanır: elle, commit'in tam hash'iyle; resimler baytı baytına aynı mı, Mac'te ne kadar hızlı. Erken derinlik testi
  (1.2) böyle ölçüldü; ince çubukların birkaç pikseli de böyle bulundu (AMD, Apple ve WARP pikselin derinliğini gölgelendiriciden
  önce sınar; NVIDIA'nın kaba testi göstermez: yerelde `VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/radeon_icd.json` ile tümleşik AMD).

`cargo run --release -p gizmol-core --example inspect -- DOSYA...` bir dosyadan ne okunduğunu pencere açmadan döker.
`… --example archive -- KLASÖR...` klasördeki bütün dosyaları okur, çizilecek şekilleri kurar, bir girdinin PDB ve mmCIF'ini
karşılaştırır: rastgele bin girdide (2026-12-11) reddedilen ve bozuk çizim yok; fark veren iki girdi (5WTF, 8U50) dosyaların
kendi bildirdiği birimler. Alternatif konum kalıntı başına seçilir (ilk harf), dosya başına değil: yalnız `B` ile yazılmış
ligand ve sular var (girdilerin %5'i).
`… --example spoiled -- DOSYA...` gerçek dosyaları bilerek bozar (dosya başına 4000 biçim, `--cases`), uygulamanın okuduğu gibi
okur ve çizer; panik, takılma (10 sn), bellek taşması (`ulimit -v 4000000` altında süreç ölür) ve sayı olmayan bir yer
çizilecekse söyler; `--show DURUM DOSYA ÇIKTI` bir durumun dosyasını yazar, `--from N` N'inci durumdan başlar; hatalı varsa 1 ile çıkar.
CI her pazartesi depodaki dosyaları o haftanın 20 000'lik aralığıyla bozar (`spoiled.yml`; elle `from` verilebilir). 2026-12-12: 29 tohum × 4000, hatalı yok. Bulduklarından
kalan kurallar: 10⁷ Å'dan uzak atom (`FARTHEST`) dosyayı, sayı olmayan ya da o kadar uzak yeri olan kare yalnız o kareyi
reddettirir (`formats::Reached`); montaj işlemi katı olmalı (`Operation::is_rigid`); 5 Å'dan dar kutu bütünlenmez
(`Unmade::Narrow`); yapıda NaN "karede yok" demektir ve şerit o kalıntıyı atlar.
`core/tests/data/`: gerçek PDB girdileri (CC0), kaynakları README'de; `tests/entries.rs` krambini üç biçimde karşılaştırır.

Büyük yapılar: toplar ve yarım bağlar iki örnek kümesi (Gizmo'nun `MeshInstances::compact`'ı, `draw.rs`), varlık başına iş yok.
Bir kopya bellekte de kartta da 32 bayt (`CompactInstance`); ölçek, dönüş ve renk 16 bitlik: testlerde renk ve yarıçap `KEPT` payıyla
karşılaştırılır.
Şeritler ve yüzeyler (`draw.rs` `coloured`) Gizmo'nun `MeshData::compact`'ı: köşe başına 28 bayt (`CompactVertex`: yer, normal,
renk; `GpuVertex`'inkilerle aynı bitler, resim baytı baytına aynı). Kapsidin şeridi 2,0 → 1,2 GB, kartta 1239 → 997 MB; yüzeyi
kartta 2075 → 1299 MB (2026-12-11). Bu köşelerin CPU'da üçgen kopyası yok (`Mesh::cpu_vertices` boş).
Toplar ve çubuklar impostor (Gizmo'nun `MeshInstances::with_impostor`'ı, 139d6ed2, e1be2500, 3a55663d, 08679a99): kopya başına dört köşe, her piksel
küreden ya da silindirden hesaplanır; mesh (`"sphere"`, `"cylinder"`) yalnız impostor'un çizilemediği yerde (gölge,
forward-only) kullanılır, gizmol'de öyle bir yer yok. Ayrıntı kademesi yok: her top her uzaklıkta yuvarlak.
200 bin kopyadan sonra (`copies.rs`) her biri Morton sırasında 8192'lik parçalar olur: görünmeyeni motor eler.
Kalabalık toplar (ortalama yarıçap ≥ 1 Å, yani space-filling: `draw.rs`'teki `crowded`) `with_occlusion_culling` ister
(Gizmo 5cabc0b8): GPU her kopyayı çizilmiş derinliğe karşı sınar, arkada kalanı çizmez; parçalar o zaman 131 072'lik. Top-çubukta
ve licorice'te çoğu atom görünür, orada eleme kazandırdığından pahalı (3J3Q 10,2 → 17 ms), o yüzden kapalı.
Ölçüm: `GIZMOL_TURNED=dosya cargo test --release -p gizmol how_fast_it -- --ignored --nocapture` (geçiş geçiş GPU süreleri de
yazar). 3J3Q top-çubuk 10,2 ms/kare GPU (2026-12-12; mesh'lerle 46,9, ön geçişle 77,5), space-filling 7,8 (elemesiz 14,6),
licorice 9,1.
Vulkan'da impostor'un dörtgeni şeklin en yakın noktasının derinliğinde çizilir ve erken derinlik testi arkada kalan topu
gölgelendirmeden atar (`SHADER_EARLY_DEPTH_TEST`; Windows da Vulkan'ı seçer; Metal'de yok). Köşeler yalnız kopyanın numarasını
taşır, piksel onu kendisi okur: küçük kopyalarda en pahalısı köşelerin taşıdığı veriydi. Ölçümde her biçim açılıştaki açıdan
başlar. 2026-12-12'ye dek her biçim bir öncekinin bıraktığı açıdan başlıyordu; o günkü space-filling 10,1 bu yüzden başka
bir açıdan ölçülmüştü. 1AON (59 bin atom): açılış ~1,7 s (önce ~20 s: varlık başına CPU işi).
Işık `Generic`: gölge yok, bilerek (derinliği SSAO veriyor).

## Testler

```bash
cargo test --release --workspace   # çekirdek
./target/release/gizmol --test     # görüntüleyici, 180 denetim
cargo fmt --all                    # biçim (rustfmt varsayılanı, 100 sütun)
cargo clippy --workspace --all-targets -- -D warnings
```

Ekran görüntüsü pencere açmadan: `./target/release/gizmol dosya.pdb --image /yol.png --size 1200x800` (yazısız);
`--interface` ile menüler, yazı ve paneller de çizilir. Sahibin isteği (2026-12-10): denemeler başsız çalışsın, ekranında
pencere açılmasın.

Depoda derleme sınırı yok (sahibin kararı, 2026-12-10). Bu makinede (13 GB RAM) motor 16 paralel işle belleği taşırır:
burada `CARGO_BUILD_JOBS=4` ile derle. Depo github.com/bdrtr/gizmol; ilk sürümle birlikte açıldı (sahibin kararı, 2026-12-11).

## Sürüm

`packaging/pack.sh` bu sistemin paketini `dist/`'e yapar; `release.yml` etikette (`v0.6.0`) beş makinede (Linux ve Windows x86-64 ve ARM — GitHub'ın `ubuntu-22.04-arm`, `windows-11-arm`'ı —, macOS) yapıp çalıştırır; Windows'ta hedef `rustc` host'undan (Git bash ARM'da x86-64 olabilir), WARP işlemcinin klasöründen; ilk denemede beşi de geçti (2026-12-13, `manylinux_2_34_aarch64`, `win_arm64`). Linux programı glibc 2.34'ten yenisini istememeli (RHEL 9, kümeler): sürüm işi bunu denetler, `hypot`'u (2.35) `clippy.toml` yasaklar
ve **taslak** sürüm açar: yayımlamadan önce çalışmanın `window-*` resimlerine bak. `packaging/licences.py` programın
içindeki kitaplıkların lisanslarını kaynaklarından toplar, listede olmayan bir lisansta durur. Simge `packaging/icon.xyz`
(N₃P₃ halkası), gizmol'e çizdirildi. Yazı tipinde olmayabilecek işaretler (←↑→↓≤≥○●✓; tarayıcıdaki Noto Sans'ta hiçbiri yok) `app/src/symbols.ttf`'ten, onu
`packaging/symbols.py` çizer (fonttools); yeni bir işaret yazılırsa `every_sign_written_has_a_shape_in_a_browser_too` söyler. Windows: `console.rs` çift tıklamada açılan konsolu kapatır, terminal yoksa okunamayan
dosyanın hatası pencerede çıkar; burada denemek için `x86_64-pc-windows-gnu` + Wine (öz-test geçiyor). macOS ve Windows
paketleri imzasız: sertifika sahibin kararı.
`packaging/wheel.sh` aynı programla Python paketini (wheel) yapar; `release.yml` onu da yapar, boş bir venv'e kurup Python
testlerini çalıştırır ve taslağa koyar. Taslak yayımlanınca `pypi.yml` wheel'leri sürüm sayfasından alıp PyPI'ye yükler:
PyPI'de sahibin hesabında "trusted publisher" kayıtlı (2026-12-12; `bdrtr/gizmol`, `pypi.yml`, ortam `pypi`), token yok.
Bu üç ad değişirse PyPI'deki kayıt da değişmeli. Yayımlanınca `page.yml` de
web sayfasını koyar (bdrtr.github.io/gizmol); sürümden önce sayfa burada pencere açmadan denenir: `web/build.sh`
(`WASM_BINDGEN` ile `Cargo.lock`'taki sürüm; `web` profili boyuta göre derler, çekirdek ile video kodlayıcıyı hıza göre:
hepsi boyuta göreyken yüzey %25 yavaştı), sonra playwright ile Chrome, `--headless=new --enable-unsafe-webgpu
--enable-features=Vulkan --use-angle=vulkan` ve `VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/radeon_icd.json` (tümleşik AMD çizer;
`web/index.html` Linux'ta `low-power` kartı ister: motorun istediği hızlı kart NVIDIA'dır, tarayıcı AMD'yle birleştirir, tuval boş kalır; ekran görüntüsünde tuval de var). Özellikler `docs/GUIDE.md`'de, README yeni gelen için kısa kalsın.
