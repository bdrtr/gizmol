# gizmol

Araştırmacılar için molekül görüntüleyici, Gizmo motorunda (sahibin yan projesi, 2026-12-10'da açıldı). Lisans
MIT OR Apache-2.0. İlk hedef masaüstü.

- `core/` (`gizmol-core`): motordan bağımsız model. Element verisi (`element.rs`: kovalent yarıçap Cordero 2008, vdW
  Bondi/Mantina, renk Jmol CPK; tablo Z 1–36 ve I, gerisi eflatun), XYZ okuyucu/yazıcı (`xyz.rs`: satır numaralı
  hata), bağ bulma (`bonds.rs`: r₁+r₂+0.45 Å, 0.4 Å altı kopya sayılır; uzaysal kova), örnek moleküller
  (`samples.rs`). Koordinatlar Å, `f64`; yalnız çizim `f32`'ye yuvarlar.
- `app/` (`gizmol`): görüntüleyici. `view.rs` sahne (top-çubuk, oynatma, `HotData` ile canlı yeniden yükleme),
  `orbit.rs` yörünge kamerası, `selftest.rs` pencere olmadan sürülen `--test`.
- Motor kardeş klasördeki `../Gizmo` (path bağımlılığı). `gizmo::simple` için `physics` özelliği gerekiyor.

## Testler

```bash
cargo test --release --workspace   # çekirdek
./target/release/gizmol --test     # görüntüleyici, 13 denetim
cargo fmt                          # biçim (rustfmt varsayılanı, 100 sütun)
cargo clippy --release --workspace --all-targets -- -D warnings
```

Ekran görüntüsü: `GIZMO_SCREENSHOT=/yol.png GIZMO_SCREENSHOT_FRAME=40 GIZMO_SCREENSHOT_EXIT=1 ./target/release/gizmol dosya.xyz`.

Derleme RAM sınırı `.cargo/config.toml`'da (jobs = 4).
