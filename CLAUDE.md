# gizmol

Araştırmacılar için molekül görüntüleyici, Gizmo motorunda (sahibin yan projesi, 2026-12-10'da açıldı). Lisans
MIT OR Apache-2.0. İlk hedef masaüstü. Sahibin isteği (2026-12-10): temiz, büyümeye açık mimari, biçimli kod,
herkesin rahatça katkı yapabileceği bir proje — yapı ve kurallar `CONTRIBUTING.md`'de (İngilizce, dışa dönük).

- `core/` (`gizmol-core`): motordan bağımsız model; pencere olmadan karar verilebilen her şey burada ve burada
  test edilir. `model.rs` (Trajectory/Frame), `element.rs` (118 element; tablo ASE 3.30 veri dosyalarından
  üretildi, kaynaklar dosyada), `formats/` (`FORMATS` listesi: XYZ, PDB; hata satır numaralı), `bonds.rs`
  (uzaklık + dosyanın CONECT'i), `style.rs` (gösterim biçimleri → Ball/Stick şekilleri), `samples.rs`.
- `app/` (`gizmol`): `view.rs` durum ve kare döngüsü, `draw.rs` şekiller → varlıklar, `controls.rs` tuş tablosu
  (yardım metni de buradan), `hud.rs`, `orbit.rs`, `selftest.rs` (`--test`, 15 denetim).
- Motor GitHub'daki `v0.12.0` etiketinden (git bağımlılığı). Yanındaki `../Gizmo` ile birlikte geliştirmek için
  `cargo build --config .cargo/local-gizmo.toml`; bu Cargo.lock'u değiştirir, o değişikliği commit etme.

## Testler

```bash
cargo test --release --workspace   # çekirdek
./target/release/gizmol --test     # görüntüleyici, 15 denetim
cargo fmt --all                    # biçim (rustfmt varsayılanı, 100 sütun)
cargo clippy --workspace --all-targets -- -D warnings
```

Ekran görüntüsü: `GIZMO_SCREENSHOT=/yol.png GIZMO_SCREENSHOT_FRAME=40 GIZMO_SCREENSHOT_EXIT=1 ./target/release/gizmol dosya.pdb`.

Depoda derleme sınırı yok (sahibin kararı, 2026-12-10). Bu makinede (13 GB RAM) motor 16 paralel işle belleği taşırır:
burada `CARGO_BUILD_JOBS=4` ile derle. Uzak depo yok, push yok (henüz kararlaştırılmadı).
