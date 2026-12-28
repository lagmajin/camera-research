# D 言語ポート検証（d_port）

`pwm_rolling_shutter/pwm.cpp` の光学/センサ数値コアを **D 言語へ移植できるか**の小さな実証サブセット。現時点では CoC/DoF↔defocus 半径ブリッジのごく一部だけを D2 へ手動移植し、C++ 側 `bridge_ok` / `--dof-report` と同じ数値でコンパイル・実行検証した。**`pwm.cpp` 全体の移植ではない。**

## ファイル

- `coc_bridge.d` — 薄レンズ像側 CoC 直径 `cocImageMm(f,N,s,u)` と、CoC(mm)↔defocus disk 半径(px) 変換 `coc_mm_to_defocus_radius_px` / 逆変換。`std.math`/`std.stdio` のみに依存する純粋 double/関数で、C++ の `coc_image_mm` / `coc_mm_to_defocus_radius_px` と同じ式。`main` に実行時 `assert` を内蔵。

## ツールチェイン（このマシンで発見）

- **DMD64 D Compiler v2.114.0**: `C:\D\dmd2\windows\bin64\dmd.exe`（32bit 版 `C:\D\dmd2\windows\bin\dmd.exe` も同梱）。インストーラがレジストリの Machine+User PATH に `C:\D\dmd2\windows\bin64` を追加済み。
- **LDC2 1.43.0** も存在: `C:\Users\lagma\AppData\Local\Programs\ldc2-1.43.0-windows-x64\bin\ldc2.exe`（PATH 外。`ldc2` で使うにはフルパスか PATH 追加が必要）。
- 注意: インストール直後、エージェントのシェルがインストール前のプロセス PATH を継承していて `where dmd` / `dmd --version` が最初は空だった。新しい端末を開くか、レジストリ保存の PATH（`[Environment]::GetEnvironmentVariable('Path','Machine'/'User')` を Expand して結合）を読み直すか、上記フルパスを使えば解決する。

## 検証したコマンドと実出力

ビルド成果物はリポジトリを汚さないよう TEMP でコンパイル・実行（exe/obj は TEMP に生成、実行後削除）:

```
cd /d "%TEMP%" && C:\D\dmd2\windows\bin64\dmd.exe ^
  W:\Sim\camera-research\experiments\d_port\coc_bridge.d -of=coc_bridge.exe && coc_bridge.exe
```

出力（C++ テスト実測と一致）:

```
coc=0.135281 r5um=13.5281 anchor30um/5um=3 roundtrip_coc=0.135281
D coc_bridge OK
```

対応する C++ 側の値: `cocbridge ... far_coc=0.1353mm far_r5um=13.53px anchor30um/5um=3.00px rt=0.0e+00 bridge_ok=1`、`--dof-report` の物体 20m 行 `20000,0.13528,13.53`（5µm ピッチ）。

## 再現

DMD が PATH にある新しい端末なら:

```
dmd experiments\d_port\coc_bridge.d -of=%TEMP%\coc_bridge.exe && %TEMP%\coc_bridge.exe
```

または LDC2:

```
C:\Users\lagma\AppData\Local\Programs\ldc2-1.43.0-windows-x64\bin\ldc2.exe ^
  experiments\d_port\coc_bridge.d -of=%TEMP%\coc_bridge.exe && %TEMP%\coc_bridge.exe
```

## フル移植の範囲と ABI 上の注意

`pwm.cpp` は単一 ~2700 行・外部依存は `../common/spectral_qe.hpp`（純粋数式）のみで、FFT/光学カーネル/DoF/ELM リッジ求解/Bessel 級数などの純粋数値コードは D へ移植しやすい。一方で C++ の `std::vector` / `std::array` / テンプレート / ラムダ / 関数オーバーロード / `std::mt19937` は D の `extern(C++)` ABI と直接一致しないため、**`#include` やリンクで既存 C++ を D から直接使うことはできない**。現実的な移行形態:

1. **手動移植**: 純粋数値カーネルから `.d` へ移植し、`*_ok` 相当の D `unittest` も移植して C++ と数値突合しながら緑化。複数セッションの大きな作業。
2. **C ABI ラッパ混合**: 既存 C++ を `extern "C"` の薄い境界（生ポインタ＋長さ、`vector`/RNG/テンプレートを境界の内側に隠す）で公開し、D からはその C ABI 経由で呼ぶ。資産を再利用する段階的移行向け。

この `d_port/` は新規の独立ファイルのみで、C++ のビルド・`--test`・画像/RNG 出力には一切触れない（C++ 側は `c0c9cb9` / コード状態 `f65e266` で全 `*_ok=1`・test exit 0・プッシュ済み）。
