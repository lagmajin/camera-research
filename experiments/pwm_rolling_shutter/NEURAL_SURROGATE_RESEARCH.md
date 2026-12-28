# カメラ視覚効果: フル物理計算 vs ニューラル化サロゲート比較 — 研究メモ

作成: 2026-12-26。研究マップ `OPTICS_RESEARCH.md` 由来の自主比較実験プログラム。番号付き Issue のクローズ/コメントは行わない。外部 ML フレームワーク・学習データセット・GPU・実測/実機データは使わず、単一 C++17 ファイル `pwm.cpp` の from-scratch CPU ハーネスで再現する。

## Phase 1 結果: 点ごとのレンズ場（周辺光量 cos⁴）を ELM で蒸留

対象に選んだのは、生産コードにある最も単純で滑らかな点ごとの効果 `apply_vignetting`（natural cos⁴ 周辺光量、`0fd0387`/vignetting 節）。

- **教師データは生産関数の実出力**: 数式を別実装するのではなく、64×64 の RGB 定数 1.0 画像に本番と同じ `apply_vignetting(img,64,64,30.0)` を適用し、入力が 1 なので出力 `img[i][0]` をそのまま乗算ゲイン＝教師ラベル `g(x,y)` とした。これによりフル計算オラクルは画像パイプラインの効果と完全に一致する。
- **サロゲート（ニューラル化）**: 座標 `(nx,ny)∈[-1,1]` → 固定 tanh 隠れ層 `H=48`（`a~U(-1.5,1.5)`, `b~U(-1,1)`、seed `20261227`、隠れ層は学習しない）→ 読出し `P=H+1=49` 重み（定数バイアス特徴 1 個を含む）。読出しは ridge 回帰（λ=1e-3）の正規方程式をガウス消去（部分ピボット）で closed-form 学習。**ELM / random-feature** と呼ばれる最小のニューラル基準で、深層 CNN・backprop/Adam・外部 FW・GPU・実データ訓練ではない。専用 `mt19937` で本番 RNG ストリームは消費しない（画像/RNG/回帰値は不変）。
- **データ分割**: 64²=4096 画素を専用 RNG で shuffle、学習 512 / held-out 1500（残りは評価に未使用）。
- **再現**: `camera_pwm.exe --test` の `neural vig ... neural_ok=1`（`neural_ok` は学習改善・held-out RMSE<0.05・平均予測 baseline 比・有限性のみを合否にし、速度は合否にしない）。コードはコミット `f65e266`、README にも記録。

### 測定結果（64² 教師・512 学習/1500 held-out・128² タイム・K=10 平均・このマシン/実行依存）

| 指標 | 値 |
|---|---|
| 学習 RMSE / held-out test RMSE | 0.0041 / **0.0048** |
| 平均予測 baseline RMSE | 0.0995（≈20× 改善） |
| 読出し学習パラメータ / 固定隠れ定数 | 49 / 48×3=144 |
| フル物理 `apply_vignetting` | **0.122 ms/frame** |
| ELM ニューラル推論（128², H=48） | **7.362 ms/frame**（≈60× 遅い） |

### 正直な知見（Phase 1）

- ELM サロゲートは cos⁴ の滑らかな周辺光量場を held-out RMSE ≈ 0.005 まで正確に蒸留できた。一方で、この安価な点ごとの解析効果に対しては近似誤差・固定特徴/学習コスト・推論コストを追加し、**速度はむしろ約 60× 遅く、神経化の速度優位はない**（タイムはハードウェア/実装/最適化で大きく変わる実行依存値で、合否主張はしない）。
- **座標 MLP が適合する範囲は「出力が座標だけで決まる滑らかな点ごとのレンズ場」に限られる**。カメラ視覚効果の多くはこの形ではない:
  - **空間畳み込み/リサンプリング効果**（defocus disk・多角形/モンテカルロ bokeh・FFT Airy/OTF PSF・横 CA/歪みの bilinear warp）は、出力が近傍画素やソース画像の内容に依存するため、`(x,y)` だけを入力とする座標ネットでは原理的に学べない。近傍画素ベクトルやパッチを入力とする patch-MLP / 小 CNN と、入力画像→教師画像のデータセット・空間学習ループが要る。
  - **画像統計に依存する大域効果**（veiling glare のフレーム平均ミキシング `veiling_glare_mix`）は、1 画像内ではフレーム平均が全画素一定のため座標入力への勾配が乗らず、画像レベルの条件付けか複数平均値の画像集合での学習が要る。
- 教師は生産物理モデルの出力なので、サロゲートはそのモデルを蒸留するだけで物理的正確さを増やさない。実光学の検証は実測/実機データ待ちで、Phase 1 はその代替にはならない（下記ブロッカー）。

## フル計算 vs ニューラル化: 効果別の構造と Phase 2 設計判断

| 効果 | フル計算のコスト要因 | 座標 ELM で学べるか | 必要なニューラル化 / 備考 |
|---|---|---|---|
| 周辺光量 cos⁴（Phase 1） | 低: cos/sqrt/画素 | 学べる（実証済） | 座標 ELM で十分だが速度動機は弱い（フル計算 0.122ms）。 |
| 半径/接線歪みの**変位場そのもの** | 低: 座標の関数 | 学べる | 後方写像の `rd(ru)` は座標 MLP で近似可能。ただし画素値 bilinear 補間は別。Issue #7 の逆 k1 LS 較正（`estimate_k1_ls`/`distort_forward_radius`, コミット `b0c5da7`）が、対応点から k1 を閉形式推定する軽量な解析代替になっている。 |
| 横 CA / 歪みの**画素値 warp** | 中: bilinear リサンプリング | 不可（ソース近傍依存） | patch 入力 CNN/patch-MLP、または逆写像座標場ネット＋既存 resampler の組合せ。 |
| defocus disk / 多角形 bokeh / FFT Airy PSF 畳み込み | 高: 大カーネル/FFT | 不可（近傍依存） | 入力 patch→出力 patch の CNN/patch-MLP。教師は生産 `defocus_polygon_blur`/`defocus_disk_blur`/`blur_plane`/FFT PSF 畳み込みで大量生成し、flux/重心/非負・端複製・一様場不変を検証に含める。大カーネル・高解像度の naive 畳み込みが高価な領域が神経化の仮説的優位域だが、分離可能 Gaussian や小カーネルでは Phase 1 同様フル計算が速い可能性が高い。 |
| 多バウンス glare / モンテカルロ DoF・分布レイ bokeh | 最高: 光線/散乱/サンプル数 | 不可（近傍＋確率＋大域） | 画像/patch CNN または確率サンプリングの蒸留。最もサロゲート速度優位が期待できるが、教師生成コストと学習データ規模も最大。深度バッファ/レンズデータが必要。 |

### Phase 2 を始める条件・ユーザ判断が要る分岐

1. **サロゲート種別**: 座標 ELM ハーネスは点ごとの効果用で完成。空間効果には (a) 入力を近傍画素ベクトルにした小 patch-MLP を from-scratch C++/ELM 拡張で defocus disk から蒸留する、(b) 外部 FW（libtorch / ONNX Runtime / Python 学習→C++ 推論）を導入する、(c) Python で教師パッチを一括生成・CNN 学習し C++ は推論/比較のみ、のいずれか。FW/言語/データ生成方針はユーザの選択が次の大きな分岐。
2. **最初の高価な教師効果**: 候補は defocus/polygon bokeh（空間畳み込み、既存カーネルで教師生成が容易）、FFT Airy/OTF PSF 畳み込み（#2、FFT は高価だが周波数/空間の橋渡しが必要）、多バウンス glare（#9、レンズ/散乱データ依存）。深度付き MC DoF と多バウンス glare はレンズ処方/深度/散乱データが要り、データなしでは意味のある教師を作れない。
3. **物理的正確さの限界**: サロゲートは生産物理モデルの蒸留であり、実光学の検証ではない。実測 PSF は Issue #3 `measured.npz`/HAIP/led-research（未取得）、レンズ処方/実格子対応は #1/#7/#9、実機 RAW/深度は #10 待ち。深度バッファがないと距離駆動 bokeh/DoF の自動化と MC の意味ある検証はできない。
4. **速度数値の扱い**: 0.122/7.362 ms はこのマシン・実行・K=10 平均の参考値で、ハードウェア/最適化/測定で大きく変わる。`--test` は速度を合否にせず、学習改善・held-out RMSE<0.05・平均 baseline 比・有限性のみを `neural_ok` で固定する。

## 関連

- Phase 1 コード/テスト/README: コミット `f65e266`（`apply_bloom` の後に neural vig ブロック、`neural_ok`）。
- 教師に使った生産効果: `apply_vignetting`（natural cos⁴、vignetting 節）、`defocus_disk_blur`/`defocus_polygon_blur`/`apply_defocus_disk`（bokeh/DoF 節）、`veiling_glare_mix`（#9 glare 節）、`warp_distortion_plane`/`apply_distortion`/`estimate_k1_ls`/`distort_forward_radius`（#7 歪み/逆較正）。
- 研究マップ: `OPTICS_RESEARCH.md`、PSF/低ランク・実測データ計画: `PSF_LOW_RANK_RESEARCH.md`。
