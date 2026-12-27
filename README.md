# camera-research
物理ベースのカメラシミュレーション研究。分光光学、CMOSセンサー、RAW生成、実機検証とGPU高速化。

## 実験

- [`experiments/pwm_rolling_shutter`](experiments/pwm_rolling_shutter/README.md) — PWM光源×ローリングシャッター、モノクロセンサー画像化、PTC・暗電流・固定パターン・量子化・縞スペクトルの特性計測
- [`experiments/spectral_qe`](experiments/spectral_qe/README.md) — 光源スペクトル×チャンネル量子効率の積分による電子数（合成QEモデル）

## 研究メモ・資料

- [光学・光の現象 研究マップ](OPTICS_RESEARCH.md) — Glint/Glow/Bloom/回折/フレア/散乱/構造色など30の光の現象を物理機構（鏡面微細構造・波動分光・散乱体積・レンズ伝達）で再分類し、原因・CG/シミュレータ実装フック・実装済み PSF と今後のロードマップ（P0 レンズ収差/Flare、P1 BRDF/輝点、P2 光輸送/体積/分光）を対応付けた地図。
