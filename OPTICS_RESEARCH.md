# 光学・光の現象 研究マップ — 分類・物理・CG/カメラシミュレータ実装・ロードマップ

> 物理ベースのカメラ/光学シミュレーション研究の全体地図。
> 2026-12 時点。関連実装: [`experiments/pwm_rolling_shutter`](experiments/pwm_rolling_shutter/README.md)（センサ/RAW/ローリングシャッター + 線形光 PSF・回折モデル）、[`experiments/common/spectral_qe.hpp`](experiments/common/spectral_qe.hpp)（分光×QE 積分）。
>
> 共有メモは見え方による 4 分類（①光そのものの輝き ②海・砂浜 ③カメラ/空気 ④まだある現象）で、項目間の重なりが大きかった。この資料では **物理的な光の輸送機構** で A〜D の 4 クラスタに再編し、30 の現象をすべて対応させる。重複の整理（Glow/Bloom、Glint/Sparkle/Sun Glint、Airy/Spike/Corona などの同族関係）と、当リポジトリの電子/CFA/PSF アーキテクチャから見た実装距離をまとめた。

規模ラベルは時間見積もりではなく、**必要な前提アーキテクチャと既存資産からの技術的な距離**を表す: `実装済` / `小`（PSF・畳み込み・加算/乗算レイヤ・BRDF 修飾）/ `中`（法線場・統計 NDF・BRDF/FFT 開口・表面モジュールの新設）/ `大`（光輸送・体積・BSSRDF・コヒーレント分光コア、またはパス/ボリュームレンダラ）。

---

## 全体像: 4 つの機構クラスタ

| クラスタ | 共通の物理 | 含まれる現象（EN / 日本語） | 実装の重心 |
|---|---|---|---|
| **A. 鏡面・微細ファセットの輝き** | 幾何光学。微細な法線・異方性構造・Fresnel/再帰反射が作る確率的な鏡面輝点と材料ローブ | Glint, Sparkle, Sun Glint, Sun Glitter, Scintillation, Anisotropic Highlight, Sheen, Fresnel Reflection, Retroreflection, Chatoyancy, Asterism | マイクロファセット/BRDF・法線場・統計輝点 |
| **B. 波動・分光・構造色** | 回折（開口/粒子の FT）、薄膜・多層の干渉と散乱、材料の屈折率分散 | Airy Disk, Diffraction Spike, Starburst, Corona, Anamorphic Flare, Iridescence, Pearlescence, Adularescence, Dispersion, Chromatic Aberration | 開口/粒子のフラウンホーファ回折、構造色・分光 |
| **C. 散乱・拡散・体積・集光・半透明** | 媒体に入った光の多重散乱・拡散・体積輸送・屈折集光・内部透過 | Glow, Bloom, Halation, Veiling Flare, Light Shafts, Caustics, Subsurface Scattering（+ Ghosting は D と跨る） | 拡散畳み込み/ボリューム/BSSRDF/光輸送 |
| **D. レンズ・カメラの伝達関数・収差・フレア** | 理想光学像を開口・レンズ・鏡筒・媒体が変換する PSF/OTF/MTF、収差、迷光、多重反射 | Ghosting, Veiling Flare, Bokeh, Chromatic Aberration, Diffraction Spike/Starburst/Airy/Anamorphic/Corona（B と重複）, Halation/Glow/Bloom（C と重複）, Vignetting, Distortion | PSF/CoC/開口 FT/チャンネル変換/加算フレア |

---

## A. 鏡面・微細ファセットの輝き（幾何光学・マイクロファセット BRDF）

滑らか/微細な面の鏡面反射。輝点は、光源-視線の half-vector を向く法線（マイクロファセット・波面傾斜・粒子）が作る高強度・低確率の集まり。Fresnel・異方性・再帰性が反射率と広がり方を修飾する。

| 現象 | 物理的原因・見え方 | CG/シミュレータ実装フック | 規模・当リポジトリとの距離 |
|---|---|---|---|
| **Glint** / キラッと鋭い反射点 | 微細な鏡面ファセットが作る鋭く強い鏡面反射 | マイクロファセット BRDF（GGX/Beckmann）、高解像度 NDF、確率的輝点、法線/粗さマップ | 中（表面/BRDF モジュール新設。現在のシーンは平板反射率 `kPatchRefl` のみ） |
| **Sparkle** / 微小粒子の輝き | 砂粒・露・微細粒子が個別のファセットやビーズとして輝く。Starburst/PSF が重なる | 粒子ごとの位置・法線/ビーズの統計場、輝点の加算層、PSF 畳み込み（`blur_plane`/`gaussian_kernel_1d` を流用） | 中（統計スパークル層 + 既存 PSF） |
| **Sun Glint** / 波面の瞬間反射 | 波の傾きが鏡面条件を満たす瞬間だけ光る | 波面傾斜分布（Cox–Munk 的 slope NDF）、Fresnel、時間発展する法線場 | 中（水面法線/傾斜モデル + BRDF） |
| **Sun Glitter** / 光の道 | 無数の Sun Glint が集積し、太陽-視線幾何の帯に光の道を作る | glint の空間/時間集積、視線・太陽角で決まる輝度帯、Fresnel 変調 | 中（Glint の集積。水面シーンと法線場が前提） |
| **Scintillation** / 星の瞬き | 大気の屈折率揺らぎ（シーイング）による波面変調で点光源強度が時間変動。微細ファセットではなく**大気波面**が原因 | 時間変動する位相スクリーン/波面収差、PSF・輝度の時変統計 | 中〜大（大気/波面モデル。視覚的には Sparkle の親戚だが機構は大気で B/C とも関連） |
| **Anisotropic Highlight** / 異方性ハイライト | 髪・ブラッシュ金属・配向繊維の異方性マイクロファセットが帯状に伸びる反射 | 異方性 NDF（GGX anisotropic）、接線/繊維方向、方向 PSF | 中（BRDF ローブ + 異方性ブラー。Anamorphic の横光条とは別原因） |
| **Sheen** / 柔らかい光沢 | 布・ベルベット・産毛など、浅い視角の微細繊維が作る広く柔らかい光沢 | Sheen/Cloth BRDF ローブ（Charlie など）、grazing 散乱の増強 | 中（材料 BRDF ローブ） |
| **Fresnel Reflection** / 視角で強まる反射 | 誘電体（水面など）の反射率が視線角が浅いほど増加（Schlick/Fresnel 項） | BRDF の Fresnel 項。Glint/Glitter/Sheen/水面の反射率を変調 | 小〜中（BRDF 修飾子。Glitter/水面モデルと組合せ） |
| **Retroreflection** / 逆向き反射 | コーナーキューブや屈折ビーズが光源方向へ反射（道路標識・猫の目・露の輝き） | 再帰反射 BRDF/微細構造（コーナーキューブ/ビーズ）。光源≈視線方向で強く輝く Sparkle/Glint の特殊ケースとして近似可 | 中（特殊 BRDF/微細光学） |
| **Chatoyancy** / キャッツアイの帯 | 平行な繊維/針状包有物が光を帯状に反射（内部構造の異方性反射） | 配向繊維 NDF、帯状の異方性反射（Anisotropic Highlight の材料内部版） | 中（異方性反射モジュール） |
| **Asterism** / 宝石の星形 | 特定結晶方位に並ぶ針状/繊維包有物が複数の光条（スター）を作る | 方位ごとの異方性反射光条の重ね合わせ。Starburst に見えるが原因は内部包有物で開口回折ではない | 中（Chatoyancy の多方位版） |

**重複の整理（A 周辺）**: Glint / Sparkle / Sun Glint はほぼ同じ微細鏡面現象の対象・スケール差。Sun Glitter はその空間/時間集積が作る「光の道」。Fresnel・Retroreflection・Sheen・Anisotropic は独立した輝点ではなく、BRDF の反射率項・異方性ローブ・微細構造の修飾。Scintillation だけは大気波面という別機構で、B（波動）/C（大気散乱）と境界を跨ぐ。Chatoyancy/Asterism は開口回折の Starburst と見た目が似るが、材料内部の配向包有物による異方性反射であり、物理は A（マイクロ構造反射）側。

---

## B. 波動光学: 回折・干渉・分散・構造色

波長と開口/微細構造、屈折率分散が作る色とパターン。3 つの異なる系統を含む: (1) 開口・粒子による**回折**（開口関数のフラウンホーファ FT）、(2) 薄膜・多層・層状構造の**干渉と構造色**、(3) 材料の**屈折率分散 n(λ)**。

| 現象 | 物理的原因・見え方 | CG/シミュレータ実装フック | 規模・当リポジトリとの距離 |
|---|---|---|---|
| **Airy Disk** / 点光源の回折環 | 円形開口のフラウンホーファ回折 `I=[2J1(u)/u]^2`、第 1 零半径 1.22λN | 開口関数の FT、波長別 PSF。`diffraction_sigma_um`/`blur_*` に Airy コア FWHM-Gaussian σ≈0.44λN を実装済（`optics_ok`） | **実装済（コア近似）**。Airy リング/サイドローブは Gaussian 近似で未実装 |
| **Diffraction Spike** / 細く鋭い回折光 | 絞り羽根・異形開口による鋭い光条 | 多角形開口の FT（Fraunhofer PSF）、羽根枚数・開口形状、HDR 輝点への畳み込み | 小〜中（既存 PSF/FFT/畳み込み拡張。`fft()`/`dominant_bin` を開口 FT に流用可） |
| **Starburst** / 星形に伸びる光 | 写真/CG で強調される星形回折。Spike とほぼ同じ物理 | 開口形状 FT + 輝点しきい値、回折光条の加算 | 小〜中（Diffraction Spike と同族。HDR/PSF 拡張） |
| **Anamorphic Flare** / 横長の青い光 | アナモルフィックレンズのシリンドリカル/特殊開口による異方性回折＋フレア | 異方性開口 FT（横長 PSF/ライン）、コーティングによる青み・分散、フレア加算 | 中（異方性 PSF + フレア層。D の Flare と共同） |
| **Corona** / 光冠（月・太陽の周り） | 雲の水滴・花粉など粒子群による回折環。開口がレンズでなく粒子集団で、環径 ∝ λ/粒子径 | 粒子径分布による回折（Airy と同じ FT 数学を粒子開口に適用）。大気の散乱・減衰は別 | 中（粒子/大気モデル + 回折。Airy の粒子版） |
| **Iridescence** / 虹色（シャボン玉・油膜） | 薄膜干渉で波長・角度ごとに反射強度が変わる構造色 | 薄膜干渉スペクトル（光路差 `2 n d cosθ`、波長積分した反射率）、角度依存 | 中〜大（分光計算。`common/spectral_qe.hpp` の波長積分を流用可だが薄膜モデルは新規） |
| **Pearlescence** / 真珠の奥行き光沢 | 真珠層・自動車塗装の多層プレートレットが干渉＋拡散 | 多層薄膜/プレートレット BRDF、干渉色と拡散の重畳 | 大（多層構造 BRDF） |
| **Adularescence** / ムーンストーンの青白い光 | 層状微細構造（長石 lamellae）での散乱・干渉による浮かぶ光 | 内部層構造の散乱・干渉（構造色 + BSSRDF 的拡散） | 大（材料内部構造 + 体積/散乱） |
| **Dispersion** / ダイヤのような分光 | 屈折率の波長依存 n(λ) で白光が分光（ファイア） | 波長別屈折・分光レイ、n(λ) モデル | 大（分光レイトレース。分光基礎は spectral 資産と相性） |
| **Chromatic Aberration** / 輪郭の色ずれ | レンズ分散で焦点距離/倍率が波長で異なる（軸上/倍率 CA）。Dispersion の結像上の現れ | チャンネル別倍率/平行移動、または波長別 PSF/焦点ずれ。per-channel λ PSF の姉妹 | 小〜中（PSF/チャンネル変換。D のレンズ収差としても実装） |

**重複の整理（B 周辺）**: Airy Disk / Diffraction Spike / Starburst / Corona / Anamorphic Flare はすべて「**開口または遮蔽物・粒子のフラウンホーファ回折 = 開口関数の FT**」という同族で、形（円・多角形羽根・シリンダ・粒子径）が PSF/環/光条を決める。Iridescence / Pearlescence / Adularescence は薄膜・多層・層状構造の**干渉＋拡散による構造色**、Dispersion / Chromatic Aberration は**材料分散 n(λ)** の一般現象とレンズ収差。Chatoyancy/Asterism は回折の Star と見た目が似るが、内部繊維/包有物の異方性反射（A）であり、薄膜干渉ではない。

---

## C. 散乱・拡散・体積・集光・半透明

光が媒体に入り、多重散乱・拡散・体積輸送・屈折集光・内部透過で「広がる/集まる/透ける」。画面空間のにじみ（HDR 畳み込み）と、物理的な体積/材料輸送（パス/ボリューム/BSSRDF）の両方を含む。

| 現象 | 物理的原因・見え方 | CG/シミュレータ実装フック | 規模・当リポジトリとの距離 |
|---|---|---|---|
| **Glow** / ふんわり広がる発光感 | 高輝度部から低周波に広がる光（レンズ/散乱/網膜・出力応答の PSF 裾） | 多段ガウスぼかし/低周波畳み込み、HDR 輝度しきい値 | 小（`blur_*`/畳み込み・HDR バッファ拡張）。Bloom と原因・実装が重複 |
| **Bloom** / 高輝度からあふれる光 | HDR 高輝度部分がにじむ（光学/レンズ/出力での拡散） | 輝度しきい値 + ダウンサンプル/多段ぼかし加算 | 小（Glow とほぼ同実装。高輝度限定に強調して描き分け） |
| **Halation** / ハロー | フィルム乳剤・支持体・センサ内部の反射/拡散で光の周りに色付きハロー | 広い裾の拡散カーネル + 内部反射（色/赤み）。Bloom の媒体限定版 | 小〜中（色付き広域カーネル/反射コピー。D の Ghost と関連） |
| **Veiling Flare** / ベール状フレア | 迷光・鏡筒/レンズ内面の散乱反射が黒を持ち上げコントラストを下げる | 低周波/ほぼ一様な加算ベール + 広域散乱、コントラスト圧縮 | 小〜中（加算 Veil + 広域 blur。Ghosting/Halation と共同） |
| **Light Shafts** / 光の筋 | 空気中の微粒子・霧による体積散乱（God rays）、遮蔽間を光が通る | ボリューム散乱（単/多重）、シャドウボリューム、ラジアルブラー近似 | 大（厳密はボリューム/パストレース。画面空間ラジアル blur 近似は中） |
| **Caustics** / 集光紋 | 屈折/反射で光束が集まる焦線・焦面（水底の光の網） | 光束密度の集積、水面屈折と光輸送、フォトンマッピング/パス | 大（光輸送コア。Sun Glitter は視線への直接鏡面反射、Caustics は屈折集光で別物理） |
| **Subsurface Scattering** / 柔らかく透ける光 | 耳・葉・蝋・肌など、半透明材料内の多重散乱と透過（BSSRDF） | BSSRDF/体積散乱、透過色と拡散幅、材料パラメータ | 大（BSSRDF/体積輸送。1 回の pre-CFA 畳み込みでは表現不能に近い） |

**重複の整理（C/D 周辺）**: Glow / Bloom / Halation / Veiling Flare / Ghosting は「広がり・ベール・離散像」の違いで、迷光・散乱・内部反射という原因が重なる。CG では HDR しきい値＋多段ぼかし（Glow/Bloom/Halation）、広域の加算ベール（Veiling）、PSF/開口像の減衰コピー（Ghosting）と実装が分かれる。Sun Glitter と Caustics も水面×太陽だが、前者は視線方向への鏡面反射点の集積、後者は屈折で水底/媒体に集まった光のパターンで、別の光輸送である。

---

## D. レンズ・カメラの伝達関数・収差・フレア（当シミュレータの主戦場）

理想光学像を開口・レンズ・鏡筒・フィルム/センサ媒体が変換する。PSF/OTF/MTF、開口形状、波長依存、迷光と多重反射。電子・CFA・デモザイク・WB・ローリングシャッター・PSF 畳み込みを持つ当リポジトリに最も近く、1 回の PSF/加算/変換レイヤで足すものが多い。

| 現象 | 物理的原因・見え方 | CG/シミュレータ実装フック | 規模・当リポジトリとの距離 |
|---|---|---|---|
| **Ghosting** / ゴースト | レンズ内部の多重反射で光源の像が複数・減衰・反転/色付きに写る | 反射コピーの加算（PSF/開口像を変倍・反転・減衰して複数配置） | 中（レンズ輸送レイヤ。Flare/PSF/開口形状と加算レイヤで実装可能。C の Veiling/Halation と迷光で共通） |
| **Veiling Flare** / ベール状フレア | 鏡筒/レンズ内面の散乱・迷光が画面全体の黒を持ち上げる | 広域/低周波の加算 Veil、コントラスト圧縮、`blur_*`/FFT 流用 | 小〜中（C の散乱拡散と共通。既存畳み込み/加算バッファ） |
| **Bokeh** / ボケ | ピント外れ点光源が開口形状の CoC として広がる（被写界深度） | デフォーカス CoC カーネル（円/開口多角形）、深度依存半径、開口形状 PSF | 中（深度バッファ/被写界深度が本来必要。画像全体を一様 CoC でぼかす proxy は小。回折 Gaussian PSF の姉妹） |
| **Chromatic Aberration** / 色ずれ | レンズ分散による倍率/焦点の波長差（B の Dispersion の結像現れ） | チャンネル別 倍率/平行移動、波長別 PSF/焦点ずれ | 小〜中（per-channel λ PSF + チャンネル幾何変換。`bayer_lambda_nm`/`blur_rgb_optical` の拡張） |
| **Diffraction Spike / Starburst / Airy Disk / Anamorphic / Corona** | 開口・絞り羽根・シリンドリカル光学・粒子による回折（B と重複） | 開口関数の Fraunhofer FT（円/多角形/異方性/粒子）、波長別 PSF。`fft()`/`dominant_bin` を開口 FT に流用可 | 小〜中（実装済 Airy コア `diffraction_sigma_um`/`blur_plane` の拡張） |
| **Halation / Glow / Bloom** | 媒体内拡散・HDR 高輝度のにじみ（C と重複） | 色付き広域カーネル、多段 HDR しきい値ぼかし、加算 | 小〜中（`gaussian_kernel_1d`/`blur_plane`/FFT/加算バッファ） |
| **Vignetting** / 周辺光量低下（関連・リスト外） | 斜め光束のケラレ・cos⁴ 則・瞳孔効果で周辺が暗い | 半径方向の乗算減衰マスク（CFA 前の線形像に適用） | 小（PSF と同じ線形バッファへの乗算レイヤ） |
| **Distortion / Coma / Astigmatism**（関連・リスト外） | 樽型/糸巻き歪み、視野依存のコマ・非点収差など | 幾何変換マップ、視野依存 PSF/OTF | 中（レンズ収差モデル。PSF/変換資産の拡張） |

**D の統一視点**: 回折（Airy/Spike/Starburst/Anamorphic/Corona）と Bokeh は「**開口形状が PSF/CoC を決める**」点で波動版と幾何版の姉妹。Glow/Bloom/Halation/Veiling/Ghost は「広がり・ベール・離散コピー」の違いで、迷光・散乱・内部反射という原因が C と跨る。Chromatic Aberration は Dispersion（材料 n(λ)）の結像上の現れで、per-channel の倍率/PSF 差として既存の CFA/PSF 資産に近い。

---

## シミュレータ現在地と実装ロードマップ

### 現在実装済み（`experiments/pwm_rolling_shutter/pwm.cpp`, `common/spectral_qe.hpp`）

- **線形光 pre-CFA 光学 PSF（v1, コミット 997dd88）**: `--psf {none,diffract,gaussian}`、`--f-number`、`--pixel-pitch-um`、`--psf-sigma-px`。回折 Airy コアを FWHM-Gaussian σ≈0.44 λN µm（Bayer 630/550/470nm、mono 550nm/`--illuminant mono`）で近似。分離可能・正規化・edge replicate、CFA/PRNU/ノイズ/量子化の前に適用。PWM/ローリングシャッターとは「ピーク積分 Q → 空間 PSF → 行平均 m(y)」の順で厳密に整合（空間一様 PWM・シフト不変 PSF・モーションなし）。`--psf none` は rng 順・値が不変でビット同一。`optics_ok` 単体検証（カーネル総和・フラックス保存・デルタ拡散・λ/N スケーリング）。
- CFA(RGGB)＋バイリニアデモザイク、WB（GW/SoG/GE）と光学 GE オラクル（pre-CFA/full RGB）、センサ（shot/read/dark/FPN/量子化/黒ペデスタル）、PWM/ローリングシャッター/残光、分光 QE 電子積分。
- 画像は「ピンホール + 1 回の PSF/畳み込み」のラスタ電子/CFA モデル。

### P0 — レンズ/カメラ伝達系（既存の PSF/畳み込み/FFT/CFA/加算資産で閉じる、規模 小〜中）

1. **Vignetting**（半径方向乗算マスク、最も小）。
2. **Chromatic Aberration**（per-channel 倍率/シフト/波長別 PSF）。
3. **Defocus / Bokeh**（深度 CoC カーネル、円/開口多角形。一様 CoC proxy は小、深度バッファ/被写界深度は中）。
4. **回折の拡張**: Airy リング/サイドローブ、Diffraction Spike/Starburst（多角形絞りの Fraunhofer FT）、Anamorphic 異方性開口、Corona（粒子回折）。`fft()`/`dominant_bin` を開口 FT に流用可能。
5. **Flare 系**: Glow/Bloom/Halation（HDR しきい値 + 多段/広域 Gaussian）、Veiling Flare（加算ベール + 広域散乱）、Ghosting（PSF/開口像の減衰・変倍コピー加算）。
6. **研究的に直結する測定**: 光学ローパス/回折 PSF が CFA 偽色・デモザイク・Gray-Edge 勾配バイアス（光学オラクル/GE で観測した G 勾配膨張 ≈1.4×）を緩和するかの定量化。PSF と WB/デモザイクの相互作用。

### P1 — 表面・微細輝き / BRDF（法線場・統計 NDF・BRDF ローブの新設、規模 中）

- Fresnel（Schlick）+ マイクロファセット Glint/Sparkle、Sun Glint/Sun Glitter（波面傾斜 NDF + Fresnel + 時間/集積）、Retroreflection、Sheen/Anisotropic/Cloth BRDF、Chatoyancy/Asterism（配向内部包有物の異方性反射）。水面・粒子・布・髪・標識・宝石などの表面/法線/統計モデルが前提。PSF 畳み込みとは独立の「輝点生成」層として足し、その後にレンズ PSF/Flare を重ねる構成が CG 的にも自然。

### P2 — 材料・体積・波動/分光（光輸送コア、規模 大〜別レンダラ）

- **Caustics**（屈折集光）、**Light Shafts/Volumetric Scattering**、**Subsurface Scattering/BSSRDF**、**Iridescence/Pearlescence/Adularescence**（薄膜・多層・層状構造の構造色）、**Dispersion**（分光レイ）、**Scintillation**（大気波面）。これらは 1 回の pre-CFA 畳み込みや平板 BRDF では表現できず、パストレース/ボリューム/BSSRDF/コヒーレント薄膜・分光コア、または画面空間の近似を要する。`common/spectral_qe.hpp` の波長積分・分光 QE 資産は、将来の Dispersion/Iridescence/Corona の分光計算の基礎になりうるが、光輸送・干渉・体積のコアは新規である。

---

## 元の視覚的分類（①〜④）との対応メモ

- ① 光そのものの輝き: Glint→A、Glow/Bloom→C（HDR 拡散、D の Flare/Halation と重複）、Starburst→B/D（開口回折）。
- ② 海・砂浜: Sun Glint/Sun Glitter/Fresnel/Sparkle/Sheen→A、Caustics→C（Glitter は鏡面反射集積、Caustics は屈折集光で別）。
- ③ カメラ・空気: Ghosting/Veiling Flare/Bokeh→D（Veiling/Halation/Glow/Bloom は C の散乱拡散と跨る）、Halation/Light Shafts→C、Corona→B（粒子回折）。
- ④ まだある現象: Anamorphic Flare/Diffraction Spike/Airy Disk/Chromatic Aberration→B/D（回折・分散・レンズ収差）、Iridescence/Pearlescence/Adularescence/Dispersion→B（構造色・分光）、Retroreflection/Anisotropic Highlight/Chatoyancy/Asterism→A（微細構造・異方性反射）、Subsurface Scattering→C、Scintillation→A/大気（原因は波面揺らぎで B/C と関連）。

Glow と Bloom、Glint と Sparkle/Sun Glint、Airy Disk と Diffraction Spike/Starburst/Corona/Anamorphic は、ソフトウェア/見た目/スケールで意味が重なるが、上記の機構クラスタと「開口/微細ファセット/散乱体/材料構造」の違いで描き分け・実装の優先順位付けができる。
