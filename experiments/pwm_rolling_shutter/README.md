# PWM LED とローリングシャッター

矩形波で調光する一様な光源を、行ごとに露光するCPUシミュレーター。行の出力は光強度の露光時間平均。`--image` / `--raw16` を指定すると、行の平均光をモノクロセンサー（電子数→ノイズ→飽和→量子化）を通して画像ファイルに出力する。LEDの実測モデルではない（下記「センサー／画像モード」参照）。

## ビルドと実行

```sh
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic pwm.cpp -o pwm
./pwm --test
./pwm --bench
./pwm --freq 1000 --duty 0.3 --phase 0 --row-us 20 --exposure-us 250 --rows 1080 --tau-us 100 > rows.csv
```

CSVの各行は行番号、露光開始時刻（µs）、理想矩形波の時間平均、残光モデルの時間平均。標準出力がCSVで、`--bench` の結果は標準エラーに出る。`--frame-us` でフレームの開始時刻を指定できる。

| オプション | 単位 | 既定値 |
|---|---|---:|
| --freq | Hz | 1000 |
| --duty | 0〜1 | 0.3 |
| --phase | PWM周期 | 0 |
| --row-us | µs | 20 |
| --exposure-us | µs | 250 |
| --frame-us | µs | 0 |
| --tau-us | µs | 0 |
| --rows | 行 | 1080 |
| --samples | 点、ベンチマーク用 | 4096 |
| --image <path> | PGM (P5) 出力先。省略時はCSVモード | なし |
| --raw16 <path> | ヘッダなし uint16 little-endian RAW 出力先 | なし |
| --width / --height | 画像の幅 / 高さ（高さ省略時は `--rows`） | 1920 / `--rows` |
| --scene | 一様シーンの強度（1.0 で光源ピークと等しい） | 1.0 |
| --signal-eps | 強度1.0 のときの入射電子レート [e-/s] | 4e7 |
| --full-well-e | 飽和電子数（飽和容量）[e-] | 10000 |
| --read-noise-e | 読み出しノイズ (RMS) [e-] | 5 |
| --bits | 出力ビット深度 (1〜16) | 12 |
| --seed | ノイズ用乱数シード | 42 |
| --ptc | Photon Transfer Curve 計測モード（CSVを標準出力、フィットを標準エラー） | なし |
| --ptc-samples | PTCの1点あたり標本数 | 20000 |
| --shot gaussian\|poisson | ショットノイズ: √e ガウス近似 / 厳密Poisson | gaussian |
| --dark-eps | 暗電流 [e-/s] | 0 |
| --black-dn | 黒レベル（ペデスタル）[DN] | 0 |
| --dark-sweep | 暗室で露光時間を振る計測（CSVを標準出力、フィットを標準エラー） | なし |
| --prnu | 画素感度ばらつき PRNU（相対標準偏差、光電荷に乗るゲイン） | 0 |
| --dsnu-e | 暗信号不均一 DSNU（画素ごとの電子オフセットの標準偏差 [e-]） | 0 |
| --fpn-sweep | 時間/空間分散分離の計測（--fpn-side²画素×--fpn-framesフレーム） | なし |
| --fpn-side / --fpn-frames | FPN計測の画素配列の一辺 / フレーム数 | 128 / 16 |
| --banding | 行信号のFFTによる縞スペクトル（標準出力にビン別振幅、標準エラーに理論エイリアスとの比較） | なし |
| --quant-sweep | ビット深度1〜16×信号レベルで時間分散を測り、量子化分散と読み出し分散の支配領域を比べる | なし |
| --color-model | mono / bayer（RGGBモザイク） | mono |
| --illuminant | bayer時の光源: blackbody / flat / mono | blackbody |
| --temp / --mono-nm | 黒体温度 [K] / 単色波長 [nm] | 6500 / 550 |
| --photons-per-sec | 全入射光子レート [photons/s] | 1e8 |
| --step-nm | 分光積分の波長グリッド間隔 [nm] | 5 |
| --demosaic | バイリニアデモザイク（要 `--color-model bayer`）。RAW16はRGBインターリーブ、`--image` はP6 PPMになる | なし |
| --wb | ホワイトバランス: auto（グレーワールド）/ shades（Shades-of-Gray, p=4）/ grayedge（一次Gray-Edge）/ manual（下記ゲイン）/ none | none |
| --wb-r / --wb-g / --wb-b | manual時のチャンネルゲイン | 1, 1, 1 |
| --linear | 線形ドメインパイプライン（要 `--demosaic`）: 黒レベル差し引き→電子換算でデモザイク/WB→再量子化（ペデスタル復元） | なし |
| --scene-pattern | uniform / blocks（色パッチ6面のテストチャート、要bayer） | uniform |
| --wb-failure | グレーワールド失敗の定量化と GW/SoG/Gray-Edge 比較（色パッチ混在 vs 全中立対照、中立パッチの色残りと各推定ゲインを標準エラーに） | なし |
| --psf | 光学PSF（レンズぼけ）: none（既定）/ diffract（回折AiryコアをGaussian近似）/ gaussian（`--psf-sigma-px`） | none |
| --f-number | diffract時のF値 N（σ≈0.44 λN µm、λはBayerで630/550/470nm） | 2.8 |
| --pixel-pitch-um | 画素ピッチ [µm]（PSF幅を µm→画素に換算するスケール） | 1.0 |
| --psf-sigma-px | gaussianモードのPSF標準偏差 [画素] | 1.0 |
| --ca | 横色収差（lateral CA）の強さ。R を (1+ca)、B を (1-ca)、G=1 の半径方向倍率で中心まわりにワープ（0=オフ） | 0 |
| --diffraction-report | Issue #2 波動光学: 円形瞳 FFT 回折 PSF の Airy 第一暗環検証と F1.4–F22 の 2.44λN 表を stdout に出力（計測モード、要約は stderr） | なし |
| --spike-report | Issue #2/Starburst: 多角形絞り（4/6/8辺）の FFT 回折光条と光条数則・十字スパイク比を stdout に出力（計測モード） | なし |
| --glare-report | Issue #9: 広域 veiling-glare 全画面平均ミキシングと黒標的の迷光比（面積スイープ・フラックス保存）を固定条件で stdout に出力（計測モード） | なし |
| --mtf-report | Issue #2: 回折制限 MTF（円形瞳 OTF）のカットオフ・MTF50・Nyquist 関係を F1.4–F22 で stdout に出力（計測モード） | なし |
| --vignetting | 自然周辺光量低下（cos⁴ 則）の隅半画角 [deg]。0=オフ。CFA 前の線形光学像に乗算（機械/瞳孔/テレセントリックは未モデル） | 0 |
| --distortion | 半径方向幾何歪み k1（Brown-Conrady 系一次ラジアル再サンプリング、0=オフ）。正で軸外を外側/負で内側へ移動。バレル/ピンクッション名は写像・符号規約に依存 | 0 |

理想矩形波の時間積分は完全周期の積分と端の積分を足す。位相を含むため負の時刻にも対応する。残光はPWM入力に対する単一時定数の一次遅れを周期定常状態で解いた簡略モデル。`--tau-us 0` は残光なし。LEDと蛍光体の実測モデルではない。

## センサー／画像モード

`--image` または `--raw16` を指定すると、CSVの代わりに2D画像を生成する（標準エラーに平均DNと飽和率を出す）。行ごとの露光平均（`--tau-us` 指定時は残光モデル）にシーン強度を掛け、次を画素ごとに行う。

1. 電荷 = （平均 × シーン強度 × 露光時間 × `--signal-eps`）× 画素ゲイン ＋ 暗電流 `--dark-eps` × 露光時間 ＋ 画素オフセットDSNU（暗電流のショットノイズも電荷合計に含まれる。画素ゲイン/オフセットは `--prnu` / `--dsnu-e` 指定時のみ）
2. ノイズ: ショットノイズを σ=√e のガウス近似（既定。低照度ではPoissonの歪度（1/√e）が落ちる）、または `--shot poisson` で厳密Poisson。読み出しノイズはいずれも σ=`--read-noise-e` のガウスで加算
3. 飽和: 電荷を `--full-well-e` で頭打ち（読み出しノイズによる負方向はクランプしない）
4. 量子化: `round(e / full_well × (2^bits − 1)) + --black-dn` を `[0, 2^bits−1]` にクランプ。黒ペデスタル分だけ飽和ヘッドルームを消費する

```sh
./pwm --image frame.pgm --raw16 frame.raw --width 1920 --height 1080 \
      --freq 1000 --duty 0.3 --row-us 20 --exposure-us 250
```

PGMは P5 形式（`--bits` が8以下なら1バイト/画素、9以上はPGM仕様通りビッグエンディアン2バイト）。RAW16はヘッダなし little-endian uint16、行優先。既定はモノクロ。`--color-model bayer` を付けるとRGGBベイヤーモザイクになり、チャンネル別の電子レートは共通ヘッダ [`../common/spectral_qe.hpp`](../common/spectral_qe.hpp) の分光×QE積分（合成QE）から来る。デモザイクと光学系（PSF・ビネット）は含まない。PRNU/DSNUは `--prnu` / `--dsnu-e` を指定したときだけ、その実行の間ずっと固定される1台分のセンサーとして描画される。既定値では露光250µs×4e7 e-/s = 強度1.0でちょうど満飽和（10000 e-）になる。

## Photon Transfer Curve（センサーの基本特性）

`--ptc` は真の電子数を振って各点で時間平均・時間分散を取り、DNを電子単位に戻して `var_e = slope × mean_e + intercept` をフィットする。電子単位では slope≈1、切片≈読み出しノイズ²になるはずで、傾きから実効ゲイン、切片から読み出しノイズを同定できる（飽和手前で分散が折れ下がるため、フィットには満飽和の0〜80%を使い、0%と0.5%はクランプの影響で除外する）。

```sh
./pwm --ptc --ptc-samples 100000 > ptc.csv   # フィット結果は標準エラー
```

Windows / MSVC、既定センサー（満飽和10000 e-、読み出し5 e-、12bit）での一実行:

- フィット: slope = 0.9965、intercept = 28.0 e-²（期待値: 読み出し²+量子化 ≒ 25.5）、同定した読み出しノイズ 5.29 e-（設定 5 e-）
- `--test` 内の検証（100 / 1000 / 5000 e-、各100000標本）: `var_e` は理論 `e + 25.5` に対して最大相対誤差 0.9%
- e-=0 の点は、量子化時の0クランプで平均が 1.98 e- に持ち上がり分散が 8.88 e-² に潰れる（半正規分布の truncated 統計）。黒点の見かけのばらつきを読むときの注意点として残してある
- `--shot poisson` でも同じ計測で slope = 0.999、intercept = 28.5 e-²（同定読み出し 5.33 e-）。ガウス近似との差は分散の同定には出ず、低照度の分布形状（歪度）に現れる点に注意

## 暗電流と黒レベル

`--dark-sweep` は暗室で露光時間だけを振り（0〜1s）、平均電子数の傾きから暗電流レート、切片と分散から読み出しノイズを同定する。最大暗電荷が満飽和を超えないレートを選ぶこと。

```sh
./pwm --dark-sweep --dark-eps 2000 --black-dn 256 --ptc-samples 100000 > dark.csv
```

Windows / MSVC での一実行（設定: 暗電流2000 e-/s、読み出し5 e-、12bit）:

- ペデスタル256 DNあり: 平均のフィット slope = **1999.7 e-/s**（設定2000）、切片 約0 e-。t=0 の分散は 25.5 e-² = 読み出し²+量子化 で、ノイズがクリップされずに読める
- ペデスタルなし: t=0 の平均は 1.98 e-、分散は 8.88 e-² に潰れる（半正規分布）。「読み出しノイズが小さい」のではなくADC下限で切れているだけ、という実測例
- 暗電荷が増えるにつれて分散も `dark_e + 25.5` 通りに伸びる（t=1sで 2026 e-²、暗電荷2000 e-）

## 固定パターン（PRNU/DSNU）の分離

画素ごとの応答ムラは時間ノイズと区別できる。同一センサーの複数フレームについて、画素ごとの時間分散を平均したものが時間ノイズ（ショット＋読み出し＋量子化）、画素ごとの時間平均の空間分散から時間分散/フレーム数を引いたものが固定パターン分散 FPN になる。信号を振ると FPN は `(PRNU×e)² + DSNU²` に沿って伸びるため、傾きからPRNU、切片からDSNUを同定できる。

```sh
./pwm --fpn-sweep --prnu 0.02 --dsnu-e 10 --black-dn 256 > fpn.csv
```

Windows / MSVC での一実行（128×128画素、16フレーム、設定 PRNU=0.02、DSNU=10 e-、読み出し5 e-）:

- フィット: PRNU = **0.01998**、DSNU = **10.12 e-**
- e-=5000点では時間分散 5020 e-²（理論5025.5）、補正済みFPN分散 10110 e-²（理論10100）
- `--test` 内の検証でも同条件で FPN 10127（理論10100）に一致。temporal側はショット側の理論値からずれないことも同時に確認している

## PWM縞の空間周波数解析

行信号は連続時間ではPWM周期で周期的だが、行間隔Δで行をサンプリングするため、観測される縞は行周波数 1/Δ に対して折り返されたエイリアスになる。折り返し後の周波数（cycles/row）は `alias = frac(f·Δ)` を0.5で折って得られる。`--banding` は行信号（`--rows` 以下の最大の2の冪長さ）をFFTし、ビン別振幅をCSVに出し、標準エラーで主ピークと理論エイリアスを比べる。

```sh
./pwm --banding --freq 1000 --row-us 20 --exposure-us 250 --rows 1024 > spectrum.csv
```

Windows / MSVC での確認例（n=1024、duty=0.3、行間隔20µs）:

- f=1000 Hz: 理論エイリアス 0.02 cycles/row（周期50行、ビン換算20.48）。主ピークはビン20、振幅0.304、DC 0.302。理論位置がビン境界上にあるため漏れで20と21に分散する
- f=976.5625 Hz: エイリアスが正確にビン20に乗り、主ピーク振幅0.466（`--test` でも検証）
- f=51000 Hz: 理論エイリアスは同じ0.02 cycles/rowだが主ピーク振幅は0.0061まで落ちる。露光250µsがPWM周期の12.75倍にあたるため、露光時間積分の sinc 減衰で縞が弱まる。エイリアス位置だけでは振幅は決まらない
- 露光1000µs（=PWM1周期ちょうど）: 全ビン振幅が機械ゼロ（3e-16）、DC=0.3。露光積分のヌル点では理論エイリアスが存在しても縞自体が消える

## ビット深度と量子化ノイズ

量子化ステップを `step_e = full_well / (2^bits − 1)` とすると、一様な丸め誤差の分散は `step_e²/12`。アナログノイズが十分なディザとして働く範囲では時間分散にこの項がそのまま乗り、読み出し分散 `read²` との大小で「量子化が支配的か、読み出しが支配的か」が決まる。`--quant-sweep` はビット深度1〜16と信号レベルを振って超過分散（`var_e − e − read²`）を測る（e=0点のクリップ回避のため、計測内ではペデスタルを最大DNの半分に置く。measure側で差し戻す）。

```sh
./pwm --quant-sweep --ptc-samples 100000 > quant.csv
```

Windows / MSVC での一実行（満飽和10000 e-、読み出し5 e-）:

- 支配領域のクロスオーバーは **10bit**（量子化分散が読み出し分散25 e-²を下回る最初のビット深度。9bitでは31.9 e-²、10bitでは7.96 e-²）
- ディザ十分な領域では理論通り：8bit・e-=500で超過分散129 e-²（理論128.2）、12bit・e-=0で `var_e`=25.63（理論25.50）
- ディザ不足では `step²/12` は崩れる。4bit・e-=500（ステップ666.7 e-、アナログσはステップの0.03倍）では出力が1つのDNに張り付き分散は**0**。逆にペデスタルが丁度丸め境界上に来るe-=0では、8bitで分散384 e-²（理論153の約2.5倍、境界での二値反転ゆえ）になる。量子化誤差は「信号のビン内位置とアナログノイズσ/stepの比」に依存するので、低ビット・低ノイズ条件で `step²/12` をそのまま分散予算に入れるのは危険
- 完全ディザのランプ入力（0〜満飽和を0.05 e-刻みで量子化）では、8/10/12/14bitすべてで `step²/12` に相対誤差5e-6で一致する（`--test` で固定）

## カラーRAW（分光×PWM×ベイヤー）

`--color-model bayer` は画素位置でチャンネルを切り替え（RGGB）、その画素の電子レートを分光積分のチャンネル別値に置き換える。行信号（PWM縞）は全チャンネル共通だが、チャンネルごとの電子数と飽和への近さは光源スペクトルで変わるため、縞の見え方が色温度で変わる。既定の出力はモザイクのままのRAW16／PGMで、`--demosaic` を付けるとバイリニア補間したRGB（RAW16はRGBインターリーブ、画像はP6 PPM）になる。標準エラーにチャンネル別 `eps`・平均DN・飽和率を出す。

```sh
./pwm --raw16 frame.raw --color-model bayer --illuminant blackbody --temp 3200 \
      --width 256 --height 256 --photons-per-sec 100000000
```

Windows / MSVC での一実行（256×256、露光250µs、duty0.3、行間隔20µs）:

| 黒体温度 | eps (R,G,B) [e-/s] | 平均DN (R,G,B) |
|---|---|---|
| 3200K | 2.17e7, 1.15e7, 4.47e6 | 701.7, 372.3, 143.9 |
| 6500K | 1.80e7, 1.79e7, 1.22e7 | 583.9, 576.4, 391.5 |

Bチャンネル平均DNの比は 391.5/143.9 = 2.72 で、eps比（2.725）と一致する。単色630nmでは R の eps が厳密に光子レート×0.55 になることも `--test` で固定している（共通ヘッダの積分は spectral_qe 実験と同じコードを共有する）。

### デモザイクとホワイトバランス

`--demosaic` はRGGBへの単純バイリニア補間（境界は端画素の複製）。`--wb auto` はグレーワールド仮定でチャンネル平均を共通平均に寄せるゲインを自動決定する（`--wb manual` は `--wb-r/g/b` をそのまま使う）。`--wb shades` は Shades-of-Gray（画素値の Minkowski p=4 ノルム）、`--wb grayedge` は一次 Gray-Edge（隣接画素差分の平均）からゲインを自動決定する。既定では量子化後のDNに対して処理する簡易版だが、`--linear` を付けると黒レベルを差し引いて電子換算値のドメインでデモザイク/WBを行い、最後に同じペデスタルで再量子化する。DNドメインのWBはペデスタル分だけゲインが1に引っ張られて歪むため、黒レベルがある実画像では線形側が正しい。

256×256、露光250µs、duty0.3 での比較:

| 黒体温度 | WB前 平均DN (R,G,B) | autoゲイン (R,G,B) | WB後 平均DN |
|---|---|---|---|
| 3200K | 701.7, 372.3, 143.9 | 0.581, 1.089, 2.781 | 405.7, 405.7, 405.7 |
| 6500K | 583.9, 576.4, 391.5 | 0.888, 0.898, 1.315 | 517.6, 517.6, 517.6 |

一様シーンではグレーワールドが真になるため揃うのは当然であり、ここで検証しているのは「ゲインが色温度の偏りを正しく逆算しているか」（3200KでBに約2.8倍が必要）と、恒常色シーンの厳密復元（内側画素でR/G/Bが入力値に完全一致、`--test` で固定）である。実写でのグレーワールドの失敗例は別途扱う。

黒レベル256 DNありでの比較（同条件）:

| 黒体温度 | DNモード Bゲイン | 線形モード Bゲイン |
|---|---|---|
| 3200K | 1.647 | 2.786 |
| 6500K | 1.191 | 1.316 |

ペデスタルが全チャンネルに共通オフセットとして乗るため、DNドメインのグレーワールドは暗いチャンネルほどゲインを過小評価する（3200KのBで約41%不足）。線形モードのゲインは黒レベルなしのDNモード（2.781）とほぼ一致し、再量子化後の平均DNもチャンネル間でほぼ揃う（661.5/661.6/662.1、丸め差のみ）。恒常色シーン（2000/1000/500 e-）では線形ゲインが理想値 (0.583, 1.167, 2.333) に0.1%以内で一致することも `--test` で固定している。

### グレーワールドWBが失敗する条件

グレーワールドは「シーン全体の平均が無彩色」という仮定の上に立つ。色付き被写体が混ざると平均自体が色を持つため、ゲインが理想（中立被写体から求めたゲイン）からずれる。`--wb-failure` は電子ドメインで、中立・赤・緑・青・黄・マゼンタの6パッチ（`--scene-pattern blocks` と同一チャート）を含むシーンと、全パッチ中立の対照シーンを生成し、中立パッチに残る色を測る。

```sh
./pwm --wb-failure --temp 3200 --width 256 --height 256
```

結果（色温度によらず同じ傾向。反射率の平均が支配するため）:

- 色パッチ混在時: 中立パッチのGW後RGBは (2883, 3555, 3510) e-（3200K）で、RがG/Bより約19%低く残る。色残りの広がりは **20.3%**
- 全中立の対照時: 広がりは 1e-10%（ゲインが理想と厳密一致）。失敗は光源ではなくシーン平均の色から来ることが対照実験で切り分けられる
- 理論見積もり: パッチ反射率の平均は (R,G,B)=(0.725, 0.592, 0.600) なので、GWゲインの理想に対するずれはその逆数比で決まり、中立パッチのチャンネル比は最大で1.22倍ずれる。実測20.3%と一致する

`--scene-pattern blocks` を付けた通常の画像生成でも同じチャートを描画でき、`--demosaic --linear --wb auto` を通すと全体平均は揃うが中立パッチだけが色残りする様子を確認できる。

### 高度なWB推定器（Shades-of-Gray / Gray-Edge）とその限界

グレーワールド（GW）の失敗を受けて、同じ電子ドメインの6パッチ色チャートと全中立の対照シーンで、ほかの照明推定器を比較する。`evaluate_wb_methods` は GW・Shades-of-Gray（SoG）・Gray-Edge（GE）のゲインと中立パッチの色広がりを計算し、`--wb-failure` の標準エラーに `wb_methods ...` 行として出力する。比較は `--test` にも固定してある。

ここでは `--test` と同じ黒体6500K、128×128、露光250µs、ノイズを加えない決定論的な電子ドメイン（モザイク→デモザイク→ゲイン、黒レベル/量子化なし）で比較する。

色パッチ混在シーンでの中立パッチ残差とゲイン:

| 推定器 | 残差 spread | ゲイン (R,G,B) | 傾向 |
|---|---:|---|---|
| グレーワールド | 20.30% | 0.784, 0.973, 1.437 | 理想ゲイン 0.889, 0.894, 1.320 からずれ |
| Shades-of-Gray (p=4) | **10.74%** | 0.838, 0.940, 1.346 | GW から明確に改善 |
| Gray-Edge（一次微分 p=1） | 75.99% | 1.383, 0.578, 1.834 | G が大きく潰れ GW より大幅に悪化 |

全中立の対照シーン:

- GW と SoG の残差はそれぞれ 7.1e-11%, 1.5e-11%（事実上ゼロ）で、一様シーンでは両者とも光源の色偏りを正しく逆算する。GW ゲインが理想と厳密一致することは `wb_failure_ok` で固定してある。
- GE は残差 **36.47%**、ゲイン (1,1,1) を返す。一様でテクスチャのないシーンでは隣接画素差分が全チャンネルでゼロになり、GE の推定値もゼロになる。`gains_from_estimate` は推定値が全てゼロのとき単位ゲインにフォールバックするため WB が適用されず、中立パッチの平均は光源色のキャスト (4506, 4466, 3045) e- のまま残る。

解釈と注意:

- **Shades-of-Gray** は「シーン平均が無彩色」という GW の仮定を、画素値の Minkowski p=4 ノルム（明るい画素・強いチャンネルに寄る統計）で緩和する。この色パッチ混在チャートでは中立パッチの残差を 20.30% から 10.74% へ約半分に低減した。`--wb shades` で画像パイプライン（DN と `--linear` の両方）からも使える。
- **Gray-Edge** は「シーンのエッジ（隣接画素の微分）の平均が無彩色」という別の仮定に立つ。この合成チャートは大面積のフラットな色パッチと鋭い境界だけからなり、(1) エッジがパッチ境界にしか存在せず、その色は特定のパッチ遷移に強く依存して無彩色へ平均化されないため、色付き境界がゲインを偏らせる（75.99%）。(2) 全中立の一様対照にはエッジ自体が存在せず、推定が退化する。これは GE 一般の普遍的な失敗ではなく、自然画像向けの手法が「テクスチャがなく色の付いた硬い境界だけ」という Mondrian 的な合成テストチャートでは前提を満たせない、という被写体条件による。実写真ではテクスチャ・ノイズ・多様なエッジがあり、GE が有効になりうる。`--wb grayedge` も画像パイプライン（DN/`--linear`）に配線済みだが、このチャートでは上記の限界がそのまま現れる。
- `--test` では GW/SoG の強い検証（一様対照で理想ゲインと一致、色パッチで GW 15–25% / SoG 8–15%）に加え、GE については「色パッチで GW より悪く（`ge > gw`、実測 ~76% vs ~20%）、一様対照では推定不能で残差が 1% を超える」という既知の限界を特性として固定している。GE がこのチャートで GW を上回る、または一様シーンで退化しなくなると `estimator_ok` が 0 になり `--test` の終了コードが 1 になるため、その場合は意図的な README/テスト更新が必要になる。

#### CFA/デモザイクの寄与：光学 GE オラクル

`--wb-failure` は CFA サンプリングとデモザイクの前の光学 RGB（`evaluate_wb_methods` の `full`、各画素の全チャンネル電子数）でも GE を計算し、`wb_methods optical_ge ...` 行にデモザイク後との比較を出力する（6500K、128×128、露光250µs、ノイズなし）:

| GE の測定経路 | 中立残差 | ゲイン (R,G,B) |
|---|---:|---|
| 光学（プリCFA）オラクル | 46.15% | 1.125, 0.696, 1.480 |
| デモザイク後（`--wb grayedge` と同じ CFA 経路） | 75.99% | 1.383, 0.578, 1.834 |
| （参考）理想ゲイン | — | 0.889, 0.894, 1.320 |

光学オラクルでも G ゲインが低く残差 46% と大きい。これは、この Mondrian チャートでは色パッチの飽和した境界が平均すると無彩色にならないという **シーン側のエッジ統計の崩れが、CFA やデモザイクが無くても存在する** ことを示し、GE 失敗の主因である。RGGB CFA とバイリニア補間は、G のサンプル密度が高く R/B と補間カーネルが異なるため高周波の勾配伝達がチャンネル間で非対称になり、デモザイク後の G 勾配を系統的に強める。この測定経路バイアスが残差を 46→76%、ゲインをより極端な (1.383, 0.578, 1.834) へ悪化させる副次的な要因である。Gray-Edge の注意書きで「実写真では GE が有効になりうる」と述べたのは、自然画像が平均すると無彩色に近い多様なエッジを豊富に持ち、光学/AA ボケと raw・デモザイク処理でこの CFA 勾配バイアスが和らぐ場合の話であって、飽和した硬い色境界だけの合成 Mondrian と単純バイリニア CFA というこの最悪条件にそのまま当てはまるわけではない。

再現（`--wb-failure` の既定は黒体6500K）:

```sh
./pwm --wb-failure --width 128 --height 128
./pwm --test
./pwm --raw16 shades.raw --color-model bayer --width 256 --height 256 --demosaic --wb shades
./pwm --raw16 ge.raw     --color-model bayer --width 256 --height 256 --demosaic --wb grayedge
```

## 光学系（レンズPSF・回折/ボケ）

画像生成は既定ではピンホール的な理想光学で空間のぼけ（PSF）を含まない。`--psf` を付けると、レンズの点像分布関数を線形光の電子像に適用できる。PSF は CFA サンプリング・PRNU/暗電流/DSNU・ショット/読み出しノイズ・量子化の前の、反射率×光源電子の線形ドメインに畳み込む。カーネルは正規化された分離可能な Gaussian（端は edge replicate、水平→垂直の順）で、一様面と内部デルタのフラックスを保存する。

- `--psf diffract`: 回折制限の円形開口。Airy PSF のコアを FWHM で Gaussian 近似し、σ≈0.44 λN [µm]（Airy 強度の FWHM 半径 ≈0.519 λN、Gaussian の FWHM 半径 =1.177σ から）。λ は Bayer で R/G/B=630/550/470nm、mono は 550nm または `--illuminant mono --mono-nm` の波長。`--pixel-pitch-um` で µm→画素に換算、F値は `--f-number`（既定 2.8）。絞る（N を大きくする）ほど、長波長（R）ほど回折ぼけが広い。
- `--psf gaussian`: 明示的な `--psf-sigma-px` の Gaussian。デフォーカスなどのぼけの簡易 proxy。
- `--psf none`（既定）: PSF なし。畳み込みは rng を消費しない決定論的処理で、`none` ではピーク電子像 Q と行平均 m(y) の積が PSF 追加前の se と一致し rng 呼び出し順も不変なため、画像出力は構造的にビット同一。128×128・blocks bayer・6500K・seed42 の煙テストでも mean_dn=332.573 が追加前と一致した。

ローリングシャッター/PWM との順序: PWM/リン光の照明は空間一様で、PSF は時間不変・シフト不変なので空間畳み込みと時間積分は可換である。実装は (1) PWM をピークに固定した積分光学像 Q=exposure·eps·R を構築、(2) PSF を CFA 前の各チャンネル面に適用、(3) 行ごとの露光時間窓の平均 m(y) をぼかした Q に掛けてから CFA サンプル→センサ、という順で、強い PWM 縞とローリングシャッターでもこの条件で厳密な順序になる。モーションブラー、空間的に変化する照明や PSF（ビネット・収差・被写界深度による場所依存ボケ）は扱わない。

近似と未実装: 回折は Airy コアの Gaussian 近似で、Airy のリング（サイドローブ）は無視している。収差・デフォーカスの円・ビネット・光学ローパスフィルタ・光源スペクトル×QE で重み付けしたフルスペクトル PSF 積分は未実装で、Bayer の波長は代表中心値である。将来の拡張。

`--test` に決定論的な単体検証を固定（rng なし、`optics_ok=1`）: カーネル総和=1、一様面をぼかしても dev ~4e-14 で不変、中心デルタの総和が 1 を保存し σ=1/3 でピーク 0.159/0.018 と広い σ ほど拡散・低ピーク、回折 σ が λ と N に単調増加し σ=0.44λN と一致する（R 0.776µm > B 0.579µm、N8 1.936µm > N2.8 0.678µm）。

```sh
./pwm --raw16 diff.raw --color-model bayer --scene-pattern blocks --demosaic \
      --width 256 --height 256 --seed 42 --psf diffract --f-number 8 --pixel-pitch-um 1.0
./pwm --raw16 gauss.raw --color-model bayer --scene-pattern blocks --demosaic \
      --width 256 --height 256 --seed 42 --psf gaussian --psf-sigma-px 1.5
./pwm --test   # optics_ok=1
```

Windows/MSVC、128×128・blocks bayer・6500K・seed42 の一実行（ショット/読み出しノイズと量子化あり）: psf=none mean_dn=332.573、diffract N8/pitch1 mean_dn=333.324、gaussian σ2 mean_dn=333.330、いずれも飽和 0%・エラーなし。フラックス保存の厳密な検証はノイズなしの上記 `--test` 単体テストで行い、ノイズの乗る描画 mean は縁混合・ショットノイズ σ 依存・量子化で微変する。

### 色収差（Chromatic Aberration）

`--ca` は横色収差（lateral CA）を一次元の半径方向倍率でモデル化する。CFA 前の線形光学 RGB バッファの各チャンネルを画像中心まわりに、R=(1+ca)・G=1・B=(1-ca) の倍率で bilinear・edge replicate 再サンプリングし、PSF と同じくセンサ/量子化の前に適用する。軸外の高コントラスト縁で R/B が半径方向に反対側へずれて色縁になる。PSF と同様に線形な空間変換なので、空間一様な PWM/ローリングシャッターの時間積分と可換で、順序はピーク積分像 Q → CA/PSF（空間レンズ伝達）→ 行平均 m(y) → CFA/センサ。`--ca 0`（既定）は完全オフで、ワープ関数は呼ばれず既存出力とビット同一。

実レンズの倍率差の符号・R/G/B 比はレンズ処方（アクロマート/アポクロマート等）で異なるため、この R+δ/B−δ の対称形は R/B の色縁を可視化するための一次の研究用 proxy である。軸上色収差（波長ごとの焦点ずれ）、実レンズの非対称な倍率曲線、収差の視野依存・非線形性は未モデル。波長別の回折 PSF 差（R の σ が大きい）は `--psf diffract` で別途入る。

`--test` に CA の幾何検証を固定（決定論的・rng なし、`ca_ok=1`）: 49×49・中心 (24,24) で、中心から r=10 のデルタを倍率 s=1.1 でワープするとブロブ重心が r'=11（x=35）へ外側へ、s=0.9 で r'=9（x=33）へ内側へ移動し、s=1.0 では x=34 に不変、軸上デルタは中心 (24,24) に留まることを確認する。

```sh
./pwm --raw16 ca.raw --color-model bayer --scene-pattern blocks --demosaic \
      --width 256 --height 256 --seed 42 --ca 0.01
./pwm --test   # optics_ok=1, ca_ok=1
```

### 波動回折 PSF（FFT Airy、Issue #2 の着手）

`--psf diffract` の Gaussian コア近似とは別に、複素瞳関数を FFT してフラウンホーファ回折 PSF を求める解析・検証モード `--diffraction-report` を追加した（Issue #2「回折と干渉を含む波動光学モデルで光条と解像度を予測する」の第一段）。現状は**収差ゼロの円形ハードアパーチャ・単色 550nm のみ**で、瞳半径 a=32 sample・FFT 512・開口 fill D/W=0.125。既存の 1D `fft()` を行・列の分離 2D FFT（`fft2`）にして強度 PSF と動径プロファイルを出し、Airy の第一暗環を動径最小値として測る。

Airy の第一暗環は角度半径 1.22λ/D、センサ面で直径 2.44λN（N=F値）。FFT 周波数ビンでは k1=1.22 W/D=0.61 n/a（この格子では 9.76 bin）になる。実測は **r=10.00 bin（予測 9.76、誤差 2.5%）**、未規格化 2D FFT の Parseval 則フラックス保存誤差は **3.1e-14**（丸め誤差程度、開口サンプル 3228）。`--diffraction-report` は F1.4〜F22 の表を stdout に出す。550nm の Airy 直径は F1.4=1.88µm → F22=29.5µm と N に線形比例し、FFT 物理スケール Δx=λN·fill から換算した FFT 由来直径（1.93→30.25µm）とも ~2.5% で一致する（Windows/MSVC、決定論的・rng なしの一実行）。

`--test` に `wave_ok` を固定: 第一暗環が 0.61 n/a の ±8% 以内、Parseval 相対誤差 <1e-8、開口サンプル数 >0。全テスト緑。

```sh
./pwm --diffraction-report   # FFT Airy 検証 + F1.4-F22 の 2.44λN 表（stdout）、要約は stderr
./pwm --test                 # wave_ok=1
```

Issue #2 の残り（このコミットでは Issue を閉じない）: 複素瞳への**波面収差係数**、**多角形絞りと回折光条/Starburst**、複数波長（広帯域）、MTF と格子解像度ごとの総光量誤差・計算時間、そして FFT で得た PSF の画像経路（`--psf` 畳み込み）への統合。円形・単色・収差なしの解析 Airy 解検証が、それらの基準になる。

### 多角形絞りと回折光条（Diffraction Spike / Starburst、Issue #2 続き）

`--spike-report` は、正多角形の絞り瞳（`polygon_pupil`: 辺法線角 α_i・アポセム a=R cos(π/N) の動径境界で瞳内外を判定）を `fft2` で FFT し、フラウンホーファ回折 PSF を求める。直線の絞り辺はその辺に**垂直な方向**へ回折光を 180°対向する2本の光条として伸ばす。羽根が N 枚の場合、**偶数 N では対向する平行な辺の光条が重なって N 本**、**奇数 N では対向辺がなく重ならないため 2N 本**に見える（7枚→14）。写真・望遠鏡の Starburst/Spike の標準的な説明で、4本の支持羽根や正方形絞りで十字、6枚絞りで6条などに対応する。

軸水平/垂直の正方形（4辺）瞳の FFT は x/y の sinc² 積で、軸上に強い十字光条が出る。512²・外接半径32 sample・高周波 annulus（12〜128 bin）・±15° ウェッジで軸/斜め隙間の per-pixel PSF エネルギー比を測ると、決定論的・rng なしで **cross_ratio=25.0**（4/6/8辺の予測光条数 4/6/8、瞳サンプル 2116/2680/2916、flux 5.55e8/7.03e8/7.64e8）。`--test` に `spike_ok` を固定（正方形・光条数4・open>0・cross_ratio>3。ウェッジ/annulus 依存の定性比なので閾値は緩く、実測 25 に対して十分な余裕を持たせる）。

注意: **Anamorphic Flare**（横長の青い光条・ゴースト）はシリンドリカル/アナモルフィック光学の迷光・レンズ内反射であり、虹彩絞りの回折 Spike とは別原因。ゴースト/ベール/ハレーションは Flare/Ghost 系（Issue #9 の反射経路・寄与上界省略）として、PSF 加算・多重反射モデルで別途扱う。

```sh
./pwm --spike-report   # 4/6/8辺の FFT 光条・予測光条数・flux・十字比（stdout）、要約 stderr
./pwm --test          # spike_ok=1
```

Issue #2 の残り（Airy 円形コア・多角形光条ともに Issue は閉じない）: 複素瞳への波面収差、広帯域多波長、MTF・格子解像度ごとの誤差/計算時間、FFT PSF の画像経路（`--psf`）への統合、Anamorphic/Flare 系。

参考・出典（ネット検索で確認）:

- [Diffraction spike — Wikipedia](https://en.wikipedia.org/wiki/Diffraction_spike)
- [The Physics Behind Sunbursts and Focusing Photos — PhotoShelter](https://go.photoshelter.com/photographers/blog/the-physics-behind-sunbursts-and-how-it-can-help-you-focus-your-photos/)
- [Diffraction spikes: why stars have points — Photonica](https://www.photonica.io/glossary/diffraction-spikes)
- [Diffraction Spikes: Why Stars Have Spikes in Telescope Photos — davidastro](https://davidastro.com/blogs/light-decoded/understanding-diffraction-spikes)
- [Fraunhofer Diffraction from a Square Aperture (UW Optics I lecture PDF)](https://faculty.washington.edu/seattle/gis129/575%20copy/pdf/diffraction%201.pdf)
- [Fraunhofer diffraction at straight-edged apertures (JOSA 69-5-765)](https://opg.optica.org/josa/abstract.cfm?uri=josa-69-5-765)
- [What is the difference between Diffraction Spikes and Lens Flare? — Photo StackExchange](https://photo.stackexchange.com/questions/113534/what-is-the-difference-between-diffraction-spikes-and-lens-flare)
- [Anamorphic Flare: Horizontal Streaks and Ghosts — Pro Gear DB](https://new-cinema.com/en/glossary/lens/anamorphic-flare/)

### Veiling Glare / 迷光の広域成分（Issue #9 の第一段）

ゴースト/フレア（Issue #9）のうち、レンズ内の離散的な多重反射経路（ローカルピーク）と、解像しない内部反射・散乱が画面に広く乗る広域成分（veiling glare）を分けて扱う。ここでは後者の極端な近似「全画面平均ミキシング」`veiling_glare_mix` を実装した。各画素の光の g をフレーム平均に置く `out=(1-g)in + g mean(in)` で、全画面一様なら mean=in で不変、総和も保存（`g·N·mean = g·sum(in)`）する。

実測基準（Issue #9 コメントで共有）: Imatest の EOS 20D（24-70mm F2.8L、70mm F8、フィルタなし RAW）veiling glare **0.391%**、led-research 実験103 の全画面平均ミキシング近似（白100×100・黒1画素）で黒/白比 **0.39096%**。`g=0.00391` と有限 N（100×100 中 黒1）の補正で 0.39096% を再現する。

`--glare-report` は、黒標的の面積と画面外/ボーダー光を固定した再現ハーネスを出す（100×100 線形・白=1・黒標的=0・フレーム平均のみ・追加の画面外光=0・ノイズ/量子化なし）。`g=0.00391` での黒標的/白レベル比（noiseless linear、決定論的）:

| 黒標的 | 面積比 | フレーム平均 | 黒レベル | 白レベル | 迷光比 |
|---|---|---|---|---|---|
| 1×1 | 0.0001 | 0.9999 | 0.0039096 | 1.000000 | 0.39096% |
| 10×10 | 0.01 | 0.99 | 0.0038709 | 0.999961 | 0.38711% |
| 50×50 | 0.25 | 0.75 | 0.0029325 | 0.999023 | 0.29354% |

黒標的が大きくなるとフレーム平均が下がり、黒に乗る広域 veil と白レベルが変わって比が下がる。Issue #9 コメントの提案どおり、全反射経路の列挙と広域近似を比較するときは黒標的面積と画面外光を固定し、ローカルピーク（ゴースト/コーティング波長）の省略誤差と広域成分の損失を分けて記録する。`--test` に `glare_ok` を固定（1黒画素/白比 ≈0.0039096、フラックス保存誤差 <1e-9、一様面 dev <1e-12、白レベル>0.99、rng なし）。

```sh
./pwm --glare-report
./pwm --test   # glare_ok=1
```

Issue #9 の残り（このコミットでは閉じない）: レンズ内二回反射の全列挙、Fresnel/薄膜コーティングの波長依存、入射光束と反射率/透過率の上界による除外経路の寄与評価、高輝度点光源を動かした全列挙 vs 近似の省略率/時間/総光束誤差/局所ピーク誤差の別々の報告。これらは多枚レンズの処方/光線経路データ（Issue #1/#7）を前提とする。ここで入れたのは、コメント自身が「個々の内部反射経路やゴーストを同定できない小黒標的への近似」と位置づけた広域ミキシング成分と、その比較・記録メトリクスの土台である。

参考（Issue #9 コメントで共有された実測基準）:

- [Imatest Veiling Glare（EOS 20D, 24-70mm F2.8L @70mm F8, no-filter RAW: 0.391%）](https://docs.imatest.com/2020.2/veilingglare)
- [led-research 実験103-facets note（全画面平均ミキシング 0.39096%、camera-research 0107c16 ビルドで HAIP BlackBox 公開測定と比較）](https://github.com/lagmajin/led-research/blob/b2cb318/experiments/simulation/103-facets/note.md)

### 回折制限 MTF と解像度（Issue #2 の解像度/MTF 部分）

`--mtf-report` は、回折制限のインコヒーレント円形瞳 OTF（=瞳関数の自己相関）の閉形式 MTF を計算する。規格化周波数 x=f/f_c（`f_c=1/(λN)` がインコヒーレント遮断周波数 [cycles/mm]、N=F値）で `MTF(x)=(2/π)[acos(x)−x√(1−x²)]`（0≤x≤1、x>1 で 0）。センサ上の cycles/pixel は cycles/mm × 画素ピッチ[mm]、Nyquist は 0.5 cy/px。

550nm・画素ピッチ 1µm の一実行（決定論的・rng なし）: `MTF(0.4 f_c)=0.505`、`MTF(0.5 f_c)=0.391`、MTF50=**0.404 f_c**。F2.8 で f_c=649 cy/mm=0.649 cy/px と Nyquist 0.5 を上回り（レンズが 1µm センサより高解像で、この領域は AA/OLPF とエイリアシングが効く）、N≈3.6 で f_c が Nyquist と交差、それより絞ると回折が Nyquist 前の解像度を決める（F4=0.455 cy/px、F8=0.227、F22=0.083）。F1.4–F22 の f_c [cy/mm]・[cy/px]・MTF50・回折先行フラグを `--mtf-report` が表で出す。

`--test` に `mtf_ok` を固定: MTF(0)=1、MTF(f≥f_c)=0、単調非増加、MTF(0.5)=0.38–0.40、MTF(0.4)=0.49–0.52、MTF50=0.38–0.43 f_c、f_c(550nm,F2.8)=649.35 cy/mm・0.649 cy/px、Nyquist 交差 N=3.636。全テスト緑。

```sh
./pwm --mtf-report
./pwm --test   # mtf_ok=1
```

Issue #2 の残り（Airy/Spike/MTF とも Issue は閉じない）: FFT PSF からの数値 OTF（瞳自己相関）と解析 MTF の突合、複素瞳への波面収差、多角形/開口形状 MTF、広帯域多波長、MTF/光条の画像経路（`--psf`/デモザイク/WB）への統合、格子解像度ごとの誤差・計算時間。円形・単色・収差なしの解析 Airy/MTF がそれらの基準になる。

参考（ネット検索で確認）:

- [OTF/MTF of diffraction-limited imaging systems (Montana State, EELE582)](https://www.montana.edu/jshaw/documents/18%20EELE582_S15_OTFMTF.pdf)
- [Spatial cutoff frequency — Wikipedia](https://en.wikipedia.org/wiki/Spatial_cutoff_frequency)
- [MTF — Telescope Optics（OTF は正規化した射出瞳自己相関）](https://telescope-optics.net/mtf.htm)
- [Diffraction, Optimum Aperture, and Defocus — Imatest](https://www.imatest.com/imaging/diffraction-and-optimum-aperture/)

### レンズ周辺光量低下（Vignetting、cos⁴ 則）

`--vignetting <deg>` は、レンズの自然周辺光量低下を線形光の CFA 前光学像に対する乗算マスクとして加える（`apply_vignetting`）。理想的な写真レンズでケラレが無いとき、像面照度は中心 E0 に対して `E(θ)/E(0)=cos⁴ θ`（θ は光軸と主光線のなす角、cosine-fourth law）。像面半径 r と焦点距離 f では `cos θ=f/√(f²+r²)` なので `(1+(r/f)²)^(-2)` とも等価。実装では画面中心から正規化半径 rn=r/r_corner（0→1）に θ_corner×rn を線形割当し、`cos(θ)^4` を掛ける。これは f とセンサ寸法に依存する厳密な rectilinear 幾何 `θ=atan(r/f)` の正規化 proxy で、絶対 mm 幾何は実機レンズ/RAW 比較（Issue #10 の周辺光量、#1/#7 のレンズデータ）と接続する将来課題。`--vignetting 0`（既定）は完全オフで、マスクも rng も消費しないため既存画像出力とビット同一。

主光線角 θ_corner に対する隅の相対照度 `cos⁴ θ`（決定論的な解析値）:

| θ_corner | 10° | 20° | 30° | 40° | 50° |
|---|---|---|---|---|---|
| 隅の相対照度 | 0.941 | 0.780 | 0.563 | 0.344 | 0.171 |

v1 は **natural（幾何 cos⁴）成分のみ**で、機械的ケラレ（フード/鏡筒/絞りによる遮蔽）、瞳孔収差・射出/入射瞳角の差による補正、テレセントリック/マイクロレンズ（pixel）シェーディングと色付き、被写界深度内のボケとの結合は未モデル。これらは実レンズ処方・光線経路（Issue #1/#7）と実機 RAW・センサ幾何（Issue #10）を前提とする。

`--test` に `vig_ok` を固定（決定論的・rng なし、65×65・30°）: 中心画素=1、隅=cos(30°)^4=0.5625、中心→隅で単調非増加、4隅が対称。Windows/MSVC・128×128・blocks bayer・seed42 の煙テストでは、vignetting オフ mean_dn=332.573（既存と不変）、`--vignetting 30` で mean_dn=274.213（周辺減光、飽和 0%・エラーなし）。mean_dn はシーン/ノイズ依存の参考値で、厳密な再現検証は rng なしの上記単体テスト。

```sh
./pwm --raw16 vig.raw --color-model bayer --scene-pattern blocks --demosaic \
      --width 256 --height 256 --seed 42 --vignetting 30
./pwm --test   # vig_ok=1
```

参考（ネット検索で確認）:

- [The cosine-fourth-power law of illumination — NIST J. Res. 39:213](https://nvlpubs.nist.gov/nistpubs/jres/39/jresv39n3p213_A1b.pdf)
- [Derivation of the "Cosine Fourth" Law for Falloff of Illuminance — D. Kerr](http://www.dougkerr.net/Pumpkin/articles/Cosine_Fourth_Falloff.pdf)
- [Vignetting Correction: natural / pixel / optical / mechanical の4成分 — UCSD CSE252A](https://cseweb.ucsd.edu/classes/fa11/cse252A-a/hw1/vignetting_correction.pdf)
- [Lens Vignetting: natural/optical/mechanical/pixel の原因と影響 — TechNexion](https://www.technexion.com/resources/lens-vignetting-everything-you-need-to-know/)

### 幾何レンズ歪み（Barrel/Pincushion、Brown-Conrady 系）

`--distortion <k1>` は、CFA 前の線形光学 RGB バッファに色非依存の半径方向リマップを追加する（`apply_distortion` / `warp_distortion_plane`、CA と同じ bilinear edge-replicate 再サンプラ）。出力半径 rd・正規化 rn=rd/r_corner に対し逆倍率 `scale=1+k1 rn²`、理想ソース半径 `r_u=rd/scale` を中心からの放射方向にサンプリングする一次の Brown-Conrady 風モデル。`k1>0` で軸外の内容が外側へ、`k1<0` で内側へ移動する。`k1=0`（既定）はワープをスキップし既存出力とビット同一。

符号と写真名の対応は文献・写像方向で食い違う（555Tools は barrel=k1 負/pincushion=k1 正、vision-calibration Book は k1>0=barrel と説明）。これは歪んだ半径に k を定義するか補正（逆写像）に定義するかの違いによる。そのため実装では特定レンズ処方に紐づく写真名ではなく、後方サンプリングでの数学的な半径方向変位（外側/内側）として検証する。二次 k2/k3、偏心・接線（decentering）歪み、レンズ非対称・公差は未モデル（Issue #1/#7）。

`--test` に `dist_ok` を固定（決定論的・rng なし、65×65・中心32・r=20 のデルタ）: k1=0 で重心 offset=20.000（不変）、k1=+0.3 で 21.389（外側）、k1=−0.3 で 19.000（内側）、軸上デルタは k1=+0.3 でも中心に留まる。全テスト緑。

```sh
./pwm --raw16 dist.raw --color-model bayer --scene-pattern blocks --demosaic \
      --width 256 --height 256 --seed 42 --distortion 0.3
./pwm --test   # dist_ok=1
```

Issue #7（偏心・傾き・公差を含むレンズ収差/画質）と #10（実機RAWとの幾何・周辺光量比較）に関連するが、多枚レンズの光線追跡・処方データや実機 RAW は無いため Refs のみで両 Issue は閉じない。

Sources:

- [Distortion (optics) — Wikipedia（Brown-Conrady 半径＋接線/偏心歪み）](https://en.wikipedia.org/wiki/Distortion_(optics))
- [Radial lens distortion: barrel, pincushion and how to model them — M. Pirmoradiyan](https://mohsenpirmoradiyan.com/notes/radial-lens-distortion/)
- [Brown-Conrady Distortion — vision-calibration Book（k1 符号規約）](https://vitalyvorobyev.github.io/calibration-rs/distortion.html)
- [Distortion Correction（Brown-Conrady k1/k2、逆写像 bilinear）— 555Tools](https://555tools.com/en/tools/distortion-correction)

**接線/偏心（decentering）項 p1/p2 の追加**: Brown-Conrady の一次接線項を `warp_distortion_plane` に追加した（正規化座標の逆写像。`p1=p2=0` で半径のみの経路と完全一致）。`--test` に `tang_ok` を固定（k1=0・p1=0.02 の軸外デルタで出力差 0.355、軸上デルタのピークは中心に留まり中心値 1.000、rng なし）。なお本文で「偏心・接線歪みは未モデル」とした記述のうち、一次 p1/p2 の**数値コア・単体テスト・CLI/画像パス露出は追加済み**である。`--tangent-p1`/`--tangent-p2`（既定 0。`--distortion k1` と独立に接線項のみでも発火し、p1=p2=0 なら既存出力と完全一致）で pre-CFA 光学バッファへ適用される。`--test` の `decenter rgb ... dec_ok=1` が RGB ラッパーの軸外効果と軸上ピーク不動を固定する（65×65・p1=0.02 で offaxis_diff=1.066、中心値 1.000、rng なし）。実レンズ処方による p1/p2 の較正と、二次 k2/k3、多項式化された偏心・傾き、製造公差は引き続き Issue #1/#7 のレンズデータ前提。

### 低ランク PSF 圧縮コア（Issue #3 研究メモのデータ不要部分を実装）

[`PSF_LOW_RANK_RESEARCH.md`](PSF_LOW_RANK_RESEARCH.md) の §4/§6 で設計した、外部実測データ不要の数値コアを追加した。`--psf-compress-report`（既定オフ）で合成 PSF bank に対する Jacobi SVD と圧縮メトリクスを表示する。画像/CLI パイプラインには未接続で、既存の出力・RNG 呼び出し順・テスト値は不変（`--test` の終了コード 0、全 `*_ok=1`）。

- 合成 bank: 15×15 タイル・6 標本。各 PSF を鋭い中心ガウシアン（σ=1.2px）と広いハロー（σ=4.0px）の非負・総和 1・重心 0 の混合 `PSF_j=(1-h_j)core+h_j halo`（h_j=0,0.05,0.1,0.2,0.3,0.4）とし、行列ランクがちょうど 2 であることを解析的に既知にした。
- 純 C++17 の巡回 Jacobi 固有値分解（`MᵀM` の小さなグラム行列、LAPACK/RNG なし）で特異値と右特異ベクトルを求め、`Vr Vrᵀ` の射影でランク r 再構成する。
- メトリクス（`psf_compress_ok` と report で固定）: 検出ランク=2、再構成 Frobenius 相対 RMS が rank1=0.0525 / rank2=3.0e-15（rank1 はハロー変動を落として誤差、rank2 は機械精度）、点光源 PSF のフラックス誤差 rank2=1.3e-14、重心誤差 1.3e-16、負質量 0、重心ヘルパの陽性対照（デルタを -1,+2 px で復元）。**一様場の光束と点光源の全光束は別々に検査**（Issue #3 コメントの「混ぜるな」指示）: 一様場は bilinear 4 PSF 混合（重み和 1）で定数画像が不変（dev=0）、点光源は PSF 総和=1 で別測定。
- 裾/ハロー: 最大ハロー標本（h=0.4）の半径 2.5px 包囲エネルギーは元 0.63145、rank1 0.80077（広いハローを打ち切ると小半径エネルギーが過大になり裾光束が失われる）、rank2 0.63145 で元と一致。広域ハロー/veiling を SVD 前に分離する設計の合成的な裏取り。
- メモリ: 全 bank 1350 doubles に対し rank2 の U+係数は 462 doubles。

限界: これは合成の低ランク構造と数値コアの検証であり、HAIP/led-research の実測 48 点 PSF（630/550nm、青 470nm 欠測・500–525nm 不良、640×480 走査系でレンズ単体でない）の圧縮・色ずれ・裾検証はまだ。実測 `measured.npz`/`psfs_measured.tif` は CC BY 4.0（Zabic et al. 2024, [DOI 10.25835/yu47lho4](https://doi.org/10.25835/yu47lho4)）だが未ダウンロード・未同梱。実測データ取得後に係数の画角/波長/深度補間、MTF50、前景輪郭漏れ、メモリ/計算時間、画像パイプライン接続を拡張する。Issue #3 は開いたまま `Refs #3`。#9 の広域 veiling/黒標的は `b460bb3` で導入済み（0.39096%/v=0.00391 は led-research 103 と整合）、個別ゴースト/Fresnel/コーティング・寄与上界は #1/#7 のレンズ処方/光線データ前提で未着手。

再現:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test                  # psf_compress_ok=1 を含む全 *_ok=1、終了コード 0
build\pwm\Release\camera_pwm.exe --psf-compress-report  # ランク別 RMS/フラックス/重心/負質量/EE/メモリ表
```

Sources・設計・アクセス状況は [`PSF_LOW_RANK_RESEARCH.md`](PSF_LOW_RANK_RESEARCH.md)（arxiv [1401.7642](https://arxiv.org/abs/1401.7642) / [HAIP DOI 10.25835/yu47lho4](https://doi.org/10.25835/yu47lho4) / [led-research 103 note @b2cb318](https://github.com/lagmajin/led-research/blob/b2cb318/experiments/simulation/103-facets/note.md) / [Imatest veiling](https://docs.imatest.com/2020.2/veilingglare)）。

### 波面収差 PSF と Strehl/Marechal（Issue #2 の波面収差項）

`airy_diffraction` の「零波面収差・振幅 1 の瞳」を拡張し、位相のみの円形瞳に RMS 規格化 Zernike の defocus `Z20=√3(2ρ²−1)` と一次球面収差 `Z40=√5(6ρ⁴−6ρ²+1)` を追加した（`wavefront_psf`）。係数 `d,s` は波長単位の RMS 波面誤差で、瞳関数は `exp(i·2π(d Z20 + s Z40))`。FFT 強度 PSF のピーク比を Strehl 比として、`--wavefront-report`（既定オフ）と `--test` の `wavefront_ok` で固定する。既存の `airy_diffraction`/`wave_ok` と既定の画像・RNG 経路は不変（全 `*_ok=1`、終了コード 0）。

物理的な裏取り（[Strehl ratio — Wikipedia](https://en.wikipedia.org/wiki/Strehl_ratio)、[Zernike polynomials — Wikipedia](https://en.wikipedia.org/wiki/Zernike_polynomials) / [U. Arizona Noll 規格化](https://webs.optics.arizona.edu/gsmith/Zernike.html)）:

- 位相のみの瞳は透過エネルギーを変えないため、Parseval 則 `Σ|F|² = n² Nopen` は収差量によらず保存される（実測 `flux_rel` は全水準で ~1e-14）。零収差の DC ピークは `Nopen²`（`peak0/open²=1.000000`）。
- Strehl 比は `S = |⟨e^{iφ}⟩|² = 収差時ピーク / 回折限界ピーク`。小収差では Marechal/Ruze 近似 `S ≈ exp(−σ_φ²) = exp(−(2πd)²)`（`σ_φ` は RMS 位相）。Strehl > 0.8 が "diffraction-limited" のよく使われる目安。

`--wavefront-report`（512/32、defocus RMS 掃引、球面収差 s=0）の実測:

| d [waves RMS] | Strehl 実測 | Marechal `exp(−(2πd)²)` | Parseval rel |
|---:|---:|---:|---:|
| 0.00 | 1.00000 | 1.00000 | 3.1e-14 |
| 0.02 | 0.98420 | 0.98433 | 3.8e-14 |
| 0.04 | 0.93800 | 0.93879 | 1.2e-14 |
| 0.07 | 0.81980 | 0.82412 | 1.5e-14 |
| 0.10 | 0.66063 | 0.67383 | 8.6e-15 |
| 0.15 | 0.37106 | 0.41137 | 3.3e-14 |
| 0.20 | 0.14023 | 0.20615 | 1.8e-14 |

高 Strehl 域（d≤0.07、S>0.8）では Marechal とほぼ一致（0.04: 0.938 vs 0.939、0.07: 0.820 vs 0.824）。大収差・低 Strehl 域では近似が外れる（d=0.20: 実測 0.140 vs Marechal 0.206）。これは Marechal/Ruze が高 Strehl の補正系向けの近似であるという文献上の限界どおりで、隠さず表と report 注記に記録した。`wavefront_ok` は Parseval 保存・零収差ピーク規格化・S(0)=1・Strehl 単調減少・`|S(0.04)−Marechal|<0.05` を決定論的（RNG なし）に検査する。

限界: 単一波長・スカラー回折で defocus と一次球面収差のみ。球面収差係数 `s` は `wavefront_psf` コアにあるが report 掃引/CLI 画像経路は defocus のみ。高次 Zernike、画角/色収差、FFT PSF の画像パイプライン統合、OTF/MTF の解析解突合は Issue #2 の残課題。実レンズの処方ではなく、Strehl が意味を持つのは回折限界に近い補正系に限られる（Wikipedia Limitations）研究 proxy。Issue #2 は開いたまま `Refs #2`（クローズ/コメント投稿なし）。

再現:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test                 # wavefront_ok=1 を含む全 *_ok=1、終了コード 0
build\pwm\Release\camera_pwm.exe --wavefront-report    # Strehl/Marechal/Parseval 表
```

Sources: [Strehl ratio — Wikipedia](https://en.wikipedia.org/wiki/Strehl_ratio)（Marechal/Ruze `S≈e^{−σ²}`、S>0.8 基準、Mahajan JOSA 1983 [DOI 10.1364/JOSA.73.000860](https://doi.org/10.1364/JOSA.73.000860)、Maréchal 1947）、[Zernike polynomials — Wikipedia](https://en.wikipedia.org/wiki/Zernike_polynomials) / [Zernike Polynomials — U. Arizona (Noll, RMS=1)](https://webs.optics.arizona.edu/gsmith/Zernike.html) / [janssen Zernike guide（球面収差形）](https://janssen.readthedocs.io/en/latest/guides/zernike.html)。

### 数値 FFT OTF と解析回折 MTF の突合（Issue #2）

FFT 瞳 PSF の強度を再び FFT すると、Wiener–Khinchin 則により瞳の自己相関＝インコヒーレント OTF になる。この数値 OTF を円形開口の解析回折 MTF `MTF(ν)=(2/π)(acos ν − ν√(1−ν²))`（ν=f/f_c、ν≥1 で 0）と突合するコアを追加した（`run_otf_crosscheck`、`--otf-report`、`--test` の `otf_ok`、既定オフ・既存出力/RNG 不変）。瞳半径 a=16・256 FFT では OTF 通過域は自己相関の支持半径 2a=32 bin。

実測（`--otf-report` / `--test`）:

| ν | FFT MTF | 解析 MTF |
|---:|---:|---:|
| 0.1875 | 0.76034 | 0.76267 |
| 0.4062 | 0.49871 | 0.49735 |
| 0.5938 | 0.29191 | 0.29114 |
| 0.8125 | 0.09618 | 0.09467 |

通過域 max 誤差 **0.0042**、カットオフ（2a）外リーク **5.4e-16**（自己相関が支持半径外で 0）、DC 規格化 **1.0000**、`otf_ok=1`。離散 FFT・画素化瞳による誤差を閾値 0.05 で検査する。波面収差を持つ OTF、FFT PSF の画像パイプライン統合、多角形/広帯域 MTF は引き続き Issue #2 の残課題。Issue #2 は開いたまま `Refs #2`（クローズ/コメント投稿なし）。

再現:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test         # otf_ok=1 を含む全 *_ok=1、終了コード 0
build\pwm\Release\camera_pwm.exe --otf-report  # FFT OTF vs 解析 MTF 表
```

Sources: [Optical transfer function — Wikipedia](https://en.wikipedia.org/wiki/Optical_transfer_function)、[Airy disk / diffraction-limited MTF — Wikipedia](https://en.wikipedia.org/wiki/Airy_disk)、本 README の既存 MTF/回折節（telescope-optics ほか）。

### 被写界深度・円形錯乱（CoC）と defocus disk（OPTICS_RESEARCH の Bokeh/DoF 群）

薄レンズの幾何光学で被写界深度と錯乱円を解析するコアを追加した（`coc_image_mm`/`dof_limits`/`defocus_disk_blur`、`--dof-report`、`--test` の `dof_ok`、既定オフ・既存出力/RNG 不変）。OPTICS_RESEARCH.md の Bokeh/被写界深度 クラスタに対応する研究マップ由来の追加で、番号付き Issue への Refs はない。

- **像側 CoC 直径**（mm）: 焦点距離 `f`、F 値 `N`、焦点距離 `s`、物体距離 `u`（いずれも mm、`s,u>f`）。入射瞳 `A=f/N`、像点距離 `v=f·u/(u−f)`、センサ位置 `v_s=f·s/(s−f)` として、`c = A·|v_s−v_u|/v_u`（相似三角形）。合焦 `u=s` で 0。
- **過焦点距離と被写界深度**: `H=f²/(Nc)+f`、許容錯乱円 `c`、近点 `DN=s(H−f)/(H+s−2f)`、遠点 `DF=s(H−f)/(H−s)`（`s≥H` で ∞）、DoF=`DF−DN`。F 値を絞る（N 大）と H が小さくなり DoF は広がる。

`--dof-report` の実測（f=50mm, f/2.8, c=0.03mm）:

| 焦点 s | H | 近点 DN | 遠点 DF | DoF |
|---:|---:|---:|---:|---:|
| 2.0m | 29.8m | 1.88m | 2.14m | 0.26m |
| 5.0m | 29.8m | 4.29m | 6.00m | 1.71m |
| 10m | 29.8m | 7.49m | 15.0m | 7.53m |

CoC（焦点 5m）: 物体 2m=0.271mm、3m=0.120mm、5m=0、10m=0.090mm、20m=0.135mm（近距離側の defocus が非対称に大きい）。

`--test` の `dof_ok` は決定論的（RNG なし）に検査: 合焦 CoC=0・遠方 20m で 0.1353mm、`DN<s<DF`、DoF が f/16（98.2m）> f/2.8（1.71m）、24mm f/2.8 で焦点を過焦点距離 H≈6.88m に合わせると遠点 ∞・近点 ≈H/2、一様円形（pillbox）defocus カーネルが定数画像を不変（dev=0）・デルタの総和 1.0000・半径 0 で恒等。

画像パス: 一様な幾何 defocus disk は `--defocus-blur <radius_px>`（既定 0、pre-CFA 光学バッファの PSF 後・vignetting 前に `apply_defocus_disk` で適用、0 で既存出力/RNG と完全一致）で露出済み。`dof_ok` のカーネル光束/定数/恒等検証と bayer 128² スモーク（`--defocus-blur 2.0` mean_dn=333.406、exit 0）で画像経路を確認。絞り羽根による bokeh 形状は `--bokeh-blades N`（N≥3 で多角形の幾何瞳マスク、`--bokeh-rotation <deg>` で向き指定、既定 0 で円形 pillbox）で表現する。`defocus_polygon_blur` は FFT 多角形瞳と同じ辺法線の内側判定（apothem `R cos(π/N)`、最近接辺法線との角差 δ で `r ≤ a/cos δ`）をカーネル空間で使い、`apply_defocus_disk` が sides/rotation を受けて円形/多角形を分岐する。`--test` の `bokeh_ok` は hex6・r=2 で定数保存（dev 5.6e-17）・内部デルタの光束 1.0000・ピーク 1/10 を固定し、bayer スモーク（`--defocus-blur 2.0 --bokeh-blades 6 --bokeh-rotation 15` mean_dn=333.827、exit 0）も通過する。ただし**深度依存の本物の bokeh/被写界深度レンダリングは未接続**で、`--defocus-blur` は画面全体に一様なボケである（深度バッファがなく物体距離ごとの CoC を割り当てられない）。幾何 CoC は大 defocus 側の近似で、回折/Airy・Zernike 波面 PSF（`--wavefront-report`）とは「CoC 直径 ≈ 2.44λN」のクロスオーバーで接続される。実際の被写界深度付き bokeh 画像には画素ごとの深度とレンズ瞳形状・球面収差によるボケ味が必要で、Issue #1/#7 のレンズ/光線データと深度取得に依存する。

再現:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test         # dof_ok=1 を含む全 *_ok=1、終了コード 0
build\pwm\Release\camera_pwm.exe --dof-report  # DoF/CoC 表と過焦点距離注記
```

標準的な薄レンズ・被写界深度・錯乱円・過焦点距離の公式については [Circle of confusion](https://en.wikipedia.org/wiki/Circle_of_confusion)、[Depth of field](https://en.wikipedia.org/wiki/Depth_of_field)、[Hyperfocal distance](https://en.wikipedia.org/wiki/Hyperfocal_distance) を参照（内部の決定論テストで恒等・順序・光束を検証）。

### 包囲エネルギー（EE）/ PSF 裾メトリクス（Issue #2 解像度・Issue #3 PSF 検証）

FFT 円形瞳 PSF の半径方向累積エネルギー（encircled energy）を追加した（`run_ee_demo`、`--ee-report`、`--test` の `ee_ok`、既定オフ・既存出力/RNG 不変）。Airy パターンは第1暗環（J1 の零点 x=3.8317）までに全エネルギーの約 **0.838** を含む。EE/裾積分は、Issue #3 の実測 PSF・低ランク PSF の光束/尾検証でも使えるメトリクスである（一様場/点光源の光束検査は PSF 圧縮コア側で別途実装済み）。

実測（256 FFT・瞳半径 16px、第1暗環 bin=10）:

| 半径 bin | 包囲エネルギー |
|---:|---:|
| 2 | 0.230 |
| 4 | 0.566（EE50 半径 4） |
| 8 | 0.834 |
| 10（第1暗環） | **0.839** |

Airy 理論値 0.838 に対し離散 FFT で 0.839、Parseval 誤差 1.5e-15、`ee_ok=1`（フラックス保存・EE 単調・EE50<暗環・暗環 EE が 0.70–0.95）。Issue #2/#3 は開いたまま `Refs #2 #3`（クローズ/コメント投稿なし）。

再現:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test        # ee_ok=1 を含む全 *_ok=1、終了コード 0
build\pwm\Release\camera_pwm.exe --ee-report  # EE vs 半径表と Airy 0.838 注記
```

Sources: [Airy disk / encircled energy — Wikipedia](https://en.wikipedia.org/wiki/Airy_disk)（第1暗環と包囲エネルギー `1−J0²−J1²`、J1(3.8317)=0 で ~0.838）、[Optical transfer function — Wikipedia](https://en.wikipedia.org/wiki/Optical_transfer_function)。

### ハイライト bloom / glow 画像レイヤー（OPTICS_RESEARCH Glint/Glow/Bloom 群）

明部だけを抜き出す bright-pass（輝度しきい値 = full-well 電子数に対する割合、既定 0.8）を広い円形 defocus カーネル（`defocus_disk_blur`、既定 6px）で拡散し、強度 `I` で元画像に加算する pre-CFA 光学レイヤーを追加した（`apply_bloom`、`--bloom <I>`（0=off）/`--bloom-threshold <frac>`/`--bloom-glow <px>`、既定オフ・既存出力/RNG 不変）。幾何レンズ伝達（PSF/CA/vignetting/distortion/defocus）の後・行 PWM/CFA の前に適用する。

これはレンズ/センサのハイライト拡散・グローの**視覚的な研究 proxy** で、加算合成のため意図的にエネルギーを加える非保存近似である（広域 veiling-glare のフレーム平均ミキシング `b460bb3` とは別物）。defocus disk ブラー自体は bright-pass 総和を保存する。個別ゴースト/フレア・Fresnel/コーティング（Issue #9）や実センサの bloom 機構とは異なり、深度やレンズ処方データも要さない。

`--test` の `bloom_ok` は決定論的（RNG なし）に検査: 強度 0 で完全恒等、全画素がしきい値未満なら no-op、内部ハイライト（10,10,10・しきい値 5）で近傍に halo が出て（neigh=0.2692>0）加算総量が `I×brightpass 総和`（0.7×(5×3ch)=10.5）に一致（added=10.5000）。bayer 128² スモーク（`--bloom 0.5 --bloom-threshold 0.05 --bloom-glow 3` mean_dn=467.755、飽和 0%、exit 0）も通過。OPTICS_RESEARCH 研究マップ由来の追加で番号付き Issue の Refs/クローズはなし。

再現:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test   # bloom_ok=1 を含む全 *_ok=1、終了コード 0
build\pwm\Release\camera_pwm.exe --color-model bayer --scene-pattern blocks \
  --width 128 --height 128 --rows 128 --bloom 0.5 --bloom-threshold 0.05 --bloom-glow 3 \
  --image bloom.pgm
```

概念的な参照: [Bloom (shader) — Wikipedia](https://en.wikipedia.org/wiki/Bloom_(shader_effect))、[Glare / Veiling glare](https://en.wikipedia.org/wiki/Glare_(vision))（広域散乱の物理的背景。当リポジトリの #9/Imatest 0.391% 実測は `b460bb3` の veiling メトリクスに記録）。動作検証は内部の決定論テストと画像スモークによる。

### 検証アプローチ: プロパティベース/ランダム不変量 fuzz（`fuzz_ok`）

固定の手例だけでなく、専用 seed（`mt19937 20261226`、本番 RNG は非消費）のランダム入力で光学カーネルの**構造的不変量**を一括検査する fuzz を `--test` に追加した（`fuzz_ok`、決定論的・再現可能、画像/RNG 出力への影響なし）。2026-12-26 時点で **170 ケース・worst 偏差 5.9e-14** で全て成立:

- `defocus_disk_blur` / `defocus_polygon_blur`（円形・hex/oct 多角形・sides<3 の円形委譲）: ランダム半径・回転・定数値で定数場が完全保存、内部デルタの総和=1・非負。
- `apply_bloom`: 強度 0 で完全恒等、全画素がしきい値未満なら no-op、内部ハイライトの加算総量が `I×brightpass 総和` に一致し非負・halo を生成。
- `apply_vignetting`: 奇数グリッド中心の cos⁴ マスク=1（中心不動）、非負・入力以下。
- `apply_distortion`: k1=p1=p2=0 で早期 return の完全恒等、小さい非零係数の後方ワープが有限・非負（bilinear + 端複製の凸重み）。

幾何ワープの点光源総和は拡大/縮小で変わり得るため fuzz では flux 不変量を要求せず（既存 `dist_ok`/`tang_ok` が重心・ピークで検証）、正規化畳み込みと加算レイヤの厳密に成立する不変量だけを検査している。再現は `camera_pwm.exe --test`（`fuzz_ok=1`）。

### 逆問題アプローチ: Brown-Conrady k1 の LS キャリブレーション往復（Issue #7 研究）

k1 を与えて歪み画像を作る前向きシミュレーションと対照的に、**理想点↔歪み点の対応から k1 を逆推定**する研究コアを追加した（`distort_forward_radius` / `estimate_k1_ls`、`--test` の `calib_ok`、画像/RNG 出力への影響なし）。後方ワープモデル `ru = rd/(1+k1(rd/R)²)` を `rd−ru = k1(ru rd²/R²)` と線形化し、原点を通る最小二乗で k1 を推定する。検証では、既知 k1 の理想半径 ru から歪み半径 rd を前向き分岐 `rd = 2ru/(1+√(1−4k1(ru/R)²))`（二次方程式 `(ru k1/R²)rd² − rd + ru=0` の安定な小さい根）で生成して対応点とする。

合成・ノイズなし・p1=p2=0 の厳密モデル往復（65 グリッド・R=√(32²+32²)・ru=8..24）で、k1=+0.30/−0.30/+0.05/−0.05 をそれぞれ 0.3000/−0.3000/0.0500/−0.0500 に復元（**maxerr 2.4e-16**、`calib_ok=1`）。前向き分岐の符号は既存 `dist_ok`/`tang_ok` の実測（k=+0.3 で 20→21.389、−0.3 で 19.000）と自己整合する。

**限界（正直に）**: これは同一モデルで生成した完全対応点の往復検証のみで、実レンズ較正ではない。実測の格子/点対応、ノイズ・外れ値、接線 p1/p2・高次 k2/k3、主点と R の同時推定が必要で、バレル/ピンクッションの写真名と k1 符号の対応規約の食い違いもこの合成往復では解決しない（実データは Issue #1/#7/#10、HAIP/led-research 実測 PSF と同様に未取得）。Issue #7 は開いたまま `Refs #7`（クローズ/コメント投稿なし）。再現は `camera_pwm.exe --test`（`calib_ok=1`）。Brown-Conrady の文献・符号規約は上記の歪み節（555Tools / vision-calibration / Pirmoradiyan）に記録済み。前向き分岐 `distort_forward_radius` と後方ワープ式 `ru=rd/(1+k1(rd/R)²)` の逆写像整合は `--test` の `warpinv_ok` が k=±0.30/±0.05・ru=8..24 の往復誤差 3.6e-15 で固定し、k>0 で rd>ru（外側）・k<0 で rd<ru の符号が既存 `dist_ok`/`tang_ok` の実測と一致することも確認する。

### CoC↔defocus disk の物理橋渡し（DoF/bokeh 統合）

薄レンズ DoF コアの像側 CoC 直径（mm）を、画像 defocus レイヤ `--defocus-blur` のカーネル半径（px）に変換する `coc_mm_to_defocus_radius_px` / 逆変換を追加した（画素ピッチ pitch_um µm、半径 = CoC_um/(2 pitch_um)）。`--defocus-blur` の手動半径を幾何 defocus 量と対応づける解析ユーティリティで、`--test` の `bridge_ok` が決定論的に検査する（画像/RNG 出力への影響はなし）。

実測（50mm f/2.8・焦点 5m・5µm ピッチ）: 合焦 CoC=0→半径 0、許容 CoC 30µm は 5µm ピッチで直径 6px＝**半径 3.00px** の既知アンカー、物体 20m の CoC 0.1353mm は 5µm で 13.53px・1µm で 67.6px・8µm で 8.5px（ピッチに逆比例）、mm↔px 往復変換誤差 0。`--dof-report` の CoC 表には基準ピッチ 5µm での defocus disk 半径 px 列（焦点 5m・物体 2/3/5/10/20m = 27.1/12.0/0/9.0/13.5px）も追加し、`--defocus-blur` の手動半径と対応づけられる。さらに `--test` の `lensmath_ok` が、薄レンズ式 `1/f=1/u+1/v`・相似三角形 CoC・過焦点/近点/遠点の閉形式を実装ヘルパとは別に再導出して絶対値を突合し、浮動小数点誤差（worst 0）で一致することを固定する（順序だけでなく絶対値の独立クロスチェック）。

限界: これは解析的・手動半径の対応づけであり、深度バッファがないため物体距離ごとの自動 bokeh ではない（深度/レンズデータは Issue #1/#7 依存）。幾何 disk は大 defocus 側の近似で、回折/Airy・Zernike 波面 PSF（`--wavefront-report`/`--ee-report`/`--otf-report`）との厳密なクロスオーバーは未検証・主張しない。OPTICS_RESEARCH の DoF/bokeh 統合で番号付き Issue の Refs/クローズはなし。再現は `camera_pwm.exe --test`（`bridge_ok=1`）。

### 波長/分光スケーリング検証（`spectral_ok`）

既存の波動光学ヘルパを繋ぎ、チャネル波長と回折の分光則を決定論的に固定する検証を `--test` に追加した（新規レポート旗・画像/RNG 変更はなし、`Refs #2`）。`bayer_lambda_nm` の波長は **R=630 / G=550 / B=470 nm** で R>G>B。Airy 直径 `2.44λN` は長波長・大 F 値で増え（f/2.8 で R=4.30µm > B=3.21µm）、インコヒーレント遮断周波数 `1/(λN)` は長波長・大 F 値で下がる（f/2.8 で fc R=567 < B=760 cy/mm）。Airy コアのガウシアン σ は f/2.8=0.678µm → f/8=1.936µm、`σ_px=σ_um/pitch` の往復変換誤差は 0。

横（倍率）色収差は `apply_chromatic_aberration` で別途モデル化済み。**縦色収差**（波長ごとの焦点ずれ/defocus）と、この分光 PSF の画像 RGB への波長別畳み込み統合は未実装（Zernike defocus コアは `wavefront_psf` にあるが画像経路とは未接続）。本単位は検証・資料化のみで、新しい光学効果や外部データは追加しない。再現は `camera_pwm.exe --test`（`spectral_ok=1`）。

### Airy 包囲エネルギー解析解クロスチェック（`aee_ok`）

FFT 実測の包囲エネルギー（`--ee-report`、第1暗環で ~0.839）を独立に検証するため、Bessel J0/J1 の収束級数（`bessel_Jn_int`）で Airy EE の閉形式 `1−J0²−J1²` を第1 J1 零点 x=3.83170597 に対して計算した。J1≈3e-12、J0=−0.4028、EE 解析値 **0.8378**、FFT 実測 0.8388 と diff **0.001** で一致し `aee_ok=1`。特殊関数の新規数値法による EE の解析的裏取りで、RNG/画像出力への影響はない。再現は `camera_pwm.exe --test`（`aee_ok=1`）。

### フル物理計算 vs ニューラル化サロゲート比較（Phase 1: vignetting / ELM）

カメラ視覚効果の**フル計算とニューラル化（学習サロゲート）の比較実験**プログラムを開始した。第1段は最も単純で滑らかな点ごとの効果・周辺光量 cos⁴ を対象に、外部 ML フレームワーク/データ/GPU なしの from-scratch CPU ハーネスを `--test`（`neural_ok`）に追加した。教師データは生産コードの `apply_vignetting` を 64×64 定数1画像に適用した実出力（入力1→乗算マスク=ゲイン）で、フル計算オラクルと画像パイプラインの効果を完全に一致させる。サロゲートは **ELM/random-feature**（固定 tanh 隠れ層 48 + リッジ回帰読出し 49 重み、ガウス消去で closed-form 学習、専用 seed で本番 RNG 非消費）で、深層 CNN/backprop MLP ではない再現可能な最小ニューラル基準である。

実測（64² 教師・512 学習/1500 held-out・128² タイム・このマシン/実行依存、`--test` は速度を合否にしない）:

| 指標 | 値 |
|---|---|
| 学習 RMSE / held-out RMSE | 0.0041 / **0.0048** |
| 平均予測 baseline RMSE | 0.0995（≈20× 改善） |
| 読出し学習パラメータ / 固定隠れ定数 | 49 / 48×3=144 |
| フル物理 `apply_vignetting` | **0.122 ms/frame** |
| ELM ニューラル推論 | **7.362 ms/frame**（≈60× 遅い） |

**正直な知見**: ニューラル化は解析 cos⁴ 場を held-out RMSE 0.005 程度まで正確に蒸留できたが、この安価な点ごとき効果では近似誤差・固定特徴/学習コストを追加するうえ推論も ~60× 遅く、**速度優位はない**。サロゲートが有利になり得るのは FFT PSF 畳み込み・確率/多角形 bokeh・多バウンス glare・モンテカルロ DoF などフル計算が高価な効果という仮説で、同じ「教師生成→ELM 学習→held-out 精度/タイム/パラメータ比較」ハーネスで今後拡張検証する。重要な限界: 教師は生産物理モデルの出力なのでニューラル化はそのモデルを蒸留するだけで物理的正確さを増やさず、実光学検証は #3 実測 PSF / #10 実機 RAW 待ち（未取得）。再現は `camera_pwm.exe --test`（`neural vig ... neural_ok=1`）。

## 実験記録

Linux、GCC 14.2、`-O3` の一実行。`./pwm --test` の乱数シードは42。

- 矩形波500条件を各16384点の中点サンプリングと比較。最大絶対差 8.7734e-5。サンプリングにも離散化誤差がある。
- 整数周期の露光で理想波の平均誤差 3.89e-16、定常点灯で 8.88e-16、残光モデルで 2.22e-16。
- 残光80条件を各32768点の時間積分と比較。最大絶対差 1.01e-9。瞬時値の式を独立に時間サンプリングした比較であり実測ではない。
- 1080行、4096点/行の一実行で解析積分 0.00768 ms、サンプリング 21.21 ms。約2761倍。高速化率はサンプル数、環境、測定方法に依存し、描画処理全体の速度を示さない。

以下は1080行の平均値で、縞のコントラストは `(最大−最小)/(最大＋最小)`。フレームの一部周期を含むため平均はデューティと厳密に同じにはならない。

| 周波数 | duty | phase | 行間隔 | 露光 | 最小 | 最大 | 平均 | コントラスト |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 Hz | 0.3 | 0 | 20 µs | 250 µs | 0 | 1 | 0.300222 | 1 |
| 1000 Hz | 0.3 | 0.25 | 20 µs | 250 µs | 0 | 1 | 0.292741 | 1 |
| 1000 Hz | 0.5 | 0 | 20 µs | 1000 µs | 0.5 | 0.5 | 0.5 | 0 |
| 1200 Hz | 0.5 | 0 | 10 µs | 250 µs | 0 | 1 | 0.498728 | 1 |

最初の条件では連続時間の位相は1行あたり0.02周期進むので、理想波形は50行で繰り返す。フレーム開始時刻を変えると縞は移動する。行間の標本化によって見かけの周期が変わる場合もある。高い周波数や非常に長い時刻では浮動小数点の桁落ちに注意する。
