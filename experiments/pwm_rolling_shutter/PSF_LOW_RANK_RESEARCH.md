# Issue #3 研究メモ: 実測 PSF の検証と低ランク基底圧縮

作成: 2026-12-26。対象 Issue: camera-research #3（PSF の低ランク基底による圧縮と実測 PSF 検証）、関連 #9（広域 veiling-glare と黒標的メトリクス）。

本メモは**研究・設計ブリーフ**であり、データ不要な合成 PSF bank + Jacobi SVD の数値コアと `--psf-compress-report`/`psf_compress_ok` は本メモ直後のコード単位で実装・緑化・出荷済みである（実測 HAIP/led-research データによる検証と画像パイプライン接続は未着手、§6）。外部の測定値・論文値は、Issue コメントで報告された二次引用と、今回直接 fetch した一次資料の情報を**出典ごとに区別**して記録する。測定データのダウンロードや同梱、外部数値の再計測は行っていない（捏造しない）。

---

## 1. 出典とアクセス状況（2026-12-26 時点）

| 資料 | 識別子 | アクセス状況 | このメモでの扱い |
|---|---|---|---|
| AMICA/Hayabusa 散乱光補正論文 | arXiv:1401.7642, PASJ, DOI 10.1093/pasj/psu036, M. Ishiguro | arxiv abstract ページを fetch（HTTP 200）。書誌・散乱汚染とハロー減算の大枠・~3% の反射率差・スペースウェザリングを確認 | abstract で確認できた事実は一次。Tables 1/2 の 429/553/700 nm 詳細・式(2) `A√(2π)σ` は Issue #3 コメント（8111544674）報告の二次引用で、PDF/HTML 全文の表・式は今回再読していない |
| HAIP BlackBox 実測 PSF データ | DOI 10.25835/yu47lho4（LUIS, CC BY 4.0）、Zabic, Reifenrath, Wegner, Bethge, Landes, Rudorf, Heinemann (2024)、"PSF Estimation Hyperspectral Imaging Data"、配布 data.uni-hannover.de `psfs_measured.tif`、測定論文 Nature Sci. Rep. s41598-024-84790-6 | データファイル自体は未ダウンロード。帰属・装置仕様・波長域・48点 RMS は、fetch した led-research 103 の note.md と camera-research Issue #3 コメント（8111335768）で一致して報告 | 数値・仕様は led-research 103 note（一次、fetch 済み）と Issue コメントの両方で裏取り。ファイル中身は未検証 |
| led-research 実験103（微細反射と撮影系の分離） | `lagmajin/led-research` @ `b2cb3181abdce99680012bb65ace1a0a76f9f9a9`、`experiments/simulation/103-facets/note.md` | GitHub blob を fetch（HTTP 200、53行）。方法・データ帰属・検証値・限界・再現コマンドを一次情報として確認 | 本メモの実測 PSF/veiling/重心・非負・フラックス検査の主たる一次出典。要約と短い引用、出典 URL を併記 |
| led-research 実験104（接写・2波長代用の緑偏色試行） | Issue #3 コメントの blob リンク（`104-close`） | 今回 104 の note は未 fetch。470→550 nm 代用の緑偏色は Issue コメント報告で、103 note の限界節にも2波長案の緑偏色が記載 | コメント報告 + 103 note の限界記述で裏取り。104 詳細は未精読 |
| Imatest veiling glare 実測 | docs.imatest.com/2020.2/veilingglare、Canon EOS 20D / 24–70mm f/2.8L USM / 70mm / F8 / フィルターなし RAW、ベイリンググレア比 0.391% | 103 note と camera-research Issue #9 コメント（8111336120）で報告。Imatest ページ自体は今回 fetch していない | 広域 veiling 成分 `v` の制約値としてのみ使用。**HAIP PSF とは別機種・別レンズ**で、同一光学系の PSF/散乱測定ではない |

並列研究サブエージェント（bg-1, bg-3）は深い探索の後にエラーで停止し、統合ブリーフを返さなかった。そのため本メモは Issue コメントと上記一次資料への直接アクセスで作成した。サブエージェントの未検証成果を完了として報告したものではない。

---

## 2. 実測 PSF と広域散乱の検証値（外部報告）

### 2.1 HAIP BlackBox 測定系と 48 点 PSF

led-research 103 note（@b2cb318）の「データの帰属と変換」「数値検証」による:

- HAIP BlackBox は **640×480 の走査式撮像系**であり、**レンズ単体の応答ではなく光学系+センサー全体**の PSF である。波長域 500–1000 nm（1 nm 刻み）、うち 500–525 nm は測定不良、**青 470 nm は範囲外**。
- `psfs_measured.tif` の 630 nm と 550 nm のフレームを、各 6×8 個の 20×20 タイル（=48 点/波長）に分けて `measured.npz` に収録（推定版とは別）。
- PSF の RMS 半径（48 点の中央値）: **630 nm で 2.876 px、550 nm で 4.593 px**。
- 各点像は総和 1 に正規化し、重心を双線形再配分で原点（中央）に合わせる。格子重み・PSF 重心・非負性・正規化を検査済み。
- 出典: [led-research 103 note.md @b2cb318](https://github.com/lagmajin/led-research/blob/b2cb318/experiments/simulation/103-facets/note.md)、データ [DOI 10.25835/yu47lho4](https://doi.org/10.25835/yu47lho4)（CC BY 4.0, Zabic et al. 2024, LUIS）、[配布ページ](https://data.uni-hannover.de/dataset/psf-estimation-hyperspectral-imaging-data)、[測定論文](https://www.nature.com/articles/s41598-024-84790-6)。

### 2.2 広域 veiling-glare と黒標的比

- Imatest 実測（別機種）のベイリンググレア比 **0.391%** を、広域散乱成分の制約 `v` に使用。103 note の証明節は、場所依存畳み込みとは別に広域散乱を

  `(1−v) I + v mean(I)`

  と書くと画面平均が保存され、面積率 `p` の黒部と白部の比が `v(1−p)/(1−vp)`、`p→0` で `v` になると導出する。100×100 の白に黒1画素を置いた比は **0.39096%**。
- **camera-research 側の実測と一致**: 当リポジトリの `--test`（`b460bb3` の広域 veiling 実装）は `glare black1/white=0.00390961 (0.3910%) g=0.00391 flux_rel=1.24e-13 ... glare_ok=1` を出力する。これは led-research 103 が camera-research の `pwm.cpp`（コミット `0107c164b5da842a16ee8e82b5ad9474ed323e23`）を兄弟ディレクトリから直接 include し、回折コア幅と `blur_rgb_optical` を呼んでいるためで、両リポジトリで黒標的メトリクスと `v≈0.00391` が整合する。
- 注意: この広域平均モデルは角度分布やゴーストの個別反射経路を決定しない（103 note も明記）。個別ゴースト/フレア・Fresnel/コーティング・寄与上界は多枚レンズ処方と光線経路データ（Issue #1/#7/#9）が必要で未着手。

### 2.3 AMICA の広域ハロー補正（論文）

arxiv abstract（[1401.7642](https://arxiv.org/abs/1401.7642), [PASJ DOI](https://doi.org/10.1093/pasj/psu036)）で確認した大枠: Hayabusa/AMICA の Itokawa 画像は光学系内部の光散乱で強く汚染され、長波長（>800 nm）のカラーマップ作成が困難だった。飛行中に取得した Itokawa と月の暗いハローを調べて散乱光を減算する手法を示し、補正後のデータ還元で Itokawa の相対反射率スペクトルの **~3% の領域差**を識別可能にし、色変化が主にスペースウェザリングに由来するとした。

Issue #3 コメント（8111544674）が報告する論文内の詳細（Tables 1/2 の same-AMICA 429/553/700 nm 恒星像と広域散乱フィット、式(2) のガウス積分 `A√(2π)σ`、軸対称で色ごとの裾積分を持つ広域成分）は、**今回 full text の表・式を再読していない二次引用**である。低ランク設計への示唆は、鋭い中心 PSF と広いハローを別成分として扱うこと（後述 §4.1）。

---

## 3. led-research 103 の実装・検証・限界（一次情報の要約）

[103 note.md @b2cb318](https://github.com/lagmajin/led-research/blob/b2cb318/experiments/simulation/103-facets/note.md) より、PSF/撮像系に関わる部分を要約する（店舗シーンの Mitsuba グリント/微細ファセット実験が主題だが、PSF 橋渡しと検証が含まれる）。

- **camera-research との接続**: 兄弟ディレクトリの camera-research `pwm.cpp`（`0107c16`）を直接 include し、代表波長・回折コア幅・`blur_rgb_optical` を呼ぶ。解析比較は F16・画素ピッチ 18.75 µm。**実測モードでは解析 PSF を重ねず差し替える**。測定 1 画素を出力 1 画素に対応させ、画面の相対位置で格子を合わせた試験であり、画角・センサー寸法を復元したものではない。重心を原点に合わせて色ずれを分離し、標準は 630 nm を全色に使用、2 波長案は 630/550/550 nm。
- **場所依存畳み込みのフラックス限界**: 各出力位置で隣接する最大 4 個の PSF 畳み込みを双線形補間する。重みの和は 1 で端複製なので**定数画像は保つ**が、場所依存のため**任意画像の全光束保存は保証しない**（103 note 証明節）。
- **検査済み項目**: 格子重み、PSF 重心、非負性、正規化。48 点 RMS（§2.1）、黒標的比 0.39096%（§2.2）。
- **2 波長代用の色偏色**: 青 470 nm が測定範囲外で 500–525 nm も不良なため、青を 550 nm で代用する 2 波長案（630/550/550）では乳白球の縁が緑に偏った（104-close 試行を Issue #3 コメントが報告、103 note 限界節も同趣旨）。別機種の測定を組み合わせた参考画像であり、実機検証には同一光学系で青を含む波長別の点像・迷光・画角が必要。
- **シーン側の方法論（参考）**: 3800 K 順応・線形 HDR 1920×1080 depth16・32 spp×8・同一 RNG 列・表示平滑化なし。Mitsuba 既存 BSDF、セルごとにハッシュ固定した接線法線、瓶/家具の粗さ・法線摂動は見え方の試験値で、実測材質分布や幾何的自己遮蔽は非再現。8 パスの ON−OFF 差から不偏標本分散/8 を引いて独立パスなら期待差二乗を推定する等、ノイズと反射点の分離にも言及。瓶の見た目の改善は断定できない、と正直に限界を記録している。

---

## 4. 低ランク PSF 圧縮の実装設計（次のコード単位の仕様）

Issue #3 の核心は、48 点×波長の PSF bank を低ランク基底で圧縮し、画角/波長/被写界深度方向に補間しつつ、重心・フラックス・非負性・裾（ハロー）・MTF を壊さないこと。103 note の制約（場所依存で任意画像の全光束は非保存、重心合わせ・正規化・非負検査済み、青不足で緑偏色、広域ハローは別成分）をそのまま設計条件にする。

### 4.1 広域ハローの分離

鋭い中心 PSF と広い散乱ハローを最初に分ける。AMICA の暗いハロー補正（§2.3）と 103 の広域 veiling `(1−v)I+v mean(I)`（`v≈0.00391`）は、どちらも低ランク/ほぼ定数の広域成分である。これを SVD 前に分離して 1 個の基底＋係数として保持しないと、ランクをハローに浪費し、打ち切りで裾の光束が失われる。ハローは色ごとに軸対称な広いガウシアン（Issue コメント報告の `A√(2π)σ` 積分形）または veiling 平均項として別モデル化し、中心 PSF の低ランク基底と加算合成する。

### 4.2 正規化・重心合わせと行列化

各 PSF タイル `p_j`（20×20=400 画素）について、103 note と同様に:

1. 総和を記録して `sum=1` に正規化（元のフラックスは復元用に保持）。
2. 重心を双線形再配分で原点へ（元の重心オフセットと色ずれも保持）。
3. 非負であることを確認（実測 PSF は物理的に非負）。

ベクトル化した `p_j` を列として `M`（400 × m、m = 画角点×波長。630/550 の 2 波長・48 点で m≈96）を作る。

### 4.3 SVD と係数補間

経済的 SVD `M = U Σ Vᵀ`。ランク `r` 打ち切り `M_r = U_r Σ_r V_rᵀ` は Eckart–Young より Frobenius ノルム再構成誤差を最小化する。固有 PSF は `U` の列（負のローブを持ち得る）、サンプル `j` の係数は `Σ_r V_rᵀ` の列。画角 (x,y)・波長 λ・深度に対しては**画素そのものではなく係数を補間**し、補間した係数からカーネルを再構成、重心/フラックスの記録を復元する。

純 C++17・LAPACK 非依存・RNG なしの数値経路:

- `m ≤ 96`（または N=400）なので、グラム `G = MᵀM`（m×m）を作り、**巡回 Jacobi 回転**で固有値分解して `σ²` と `V` を得る。`σ > tol` について `U = M V Σ⁻¹`。または one-sided Jacobi SVD を `M` に直接適用する。決定論的で外部ライブラリ不要。
- 代替に直交/べき乗反復で上位 r 個を求める経路も可。合成ランク 1/ランク 2 bank（特異値既知）と直交性 `UᵀU=I`、Parseval/`Σ² = eig(MᵀM)` で検証する。
- 計算量: Jacobi スイープ O(m³)、再構成 O(N m r)。メモリは全 bank O(N m) に対し基底+係数 O(N r + m r)。基底数 r と RMS/フラックス/重心/MTF50/メモリ/時間のトレードオフをレポートする。

### 4.4 検証メトリクス（一様場と点光源を別々に）

Issue #3 コメント（8111335768）は「一様場の平均と点光源の全光束を別々に検査せよ、混ぜるな」と指示する。103 note も場所依存補間で任意画像の全光束が非保存であることを警告する。低ランク打ち切りはさらにフラックス誤差を増やすため、分けて測る:

1. **再構成 RMS**: ランク r ごとの Frobenius/タイル平均誤差（単調非増加）。目標（例: タイルあたり <1%）に必要な r を報告。
2. **フラックス**: 再構成 PSF の総和と 1 の差。さらに画像経路で (a) 一様定数場が定数のまま（重み和 1・端複製、103 note の定数保存保証）、(b) 孤立点光源の出力総光束が入力と等しい、を別々に確認。平均を 1 つの数に混ぜない。
3. **重心**: 再構成/補間後の PSF 重心誤差（px）と色依存重心ずれ。470 nm の青を 550 nm で黙って代用しない。代用する場合は緑偏色/Δ重心として明示的に報告（103/104 の教訓）。
4. **非負性**: 打ち切り後の負画素数と負の質量。物理 PSF は非負。クリップする場合はクリップ質量と、クリップで変わるフラックスを再正規化して報告（暗黙クリップでフラックスを隠さない）。
5. **裾/包囲エネルギーと前景輪郭漏れ**: 半径ごとの包囲エネルギー、黒標的比 `v(1−p)/(1−vp)` と黒1/白100 = 0.39096%、鋭い暗/明エッジでの前景輪郭への漏れを、広域平均 veiling と局所 PSF/ハロー畳み込みで比較。広域平均 `mean(I)` は明部の光を隣接する暗い前景輪郭へ大きく漏らす（前景輪郭漏れ）。局所ハロー畳み込みは空間的により局所的で漏れ方が異なる。
6. **MTF**: 再構成/実測 PSF を FFT して MTF50・カットオフ誤差、630/550 nm の色差。
7. **メモリ/計算時間 vs 基底数**、画角/深度/波長の係数補間誤差。

### 4.5 外部データなしで今すぐ実装・検証できる範囲

実測 `measured.npz`/`psfs_measured.tif` は camera-research に同梱されていない（CC BY 4.0 なので帰属表示 Zabic et al. 2024 で再配布可能だが、今回ダウンロード/コピーはしていない）。一方、**合成 PSF bank と Jacobi/直交反復の数値コア、上記メトリクスは外部データなしで実装・検証できる**:

- 既存ヘルパ（回折コア幅 `diffraction_sigma_um`、Airy/多角形瞳 `airy_diffraction`/`polygon_pupil`/`spike_diffraction`、`blur_plane`、被写界深度/CoC 相当、`fft2`）で F 値・画素ピッチ・デフォーカス・波長に依存する PSF を生成し、画角/波長方向の既知の低ランク構造（分離可能な動径+色成分など、特異値既知）を持たせる。
- 決定論的（RNG なし、または既存 seed 42 のストリームを消費しない独立経路）。新しいレポート `--psf-compress-report`（仮）と `psf_compress_ok`（仮）を、**既定オフ・既存出力/RNG 順/テスト値不変**で追加する計画。

実測 48 点での圧縮・裾・色ずれ検証は、兄弟 `led-research` チェックアウトまたは [data.uni-hannover.de 配布](https://data.uni-hannover.de/dataset/psf-estimation-hyperspectral-imaging-data)（[DOI](https://doi.org/10.25835/yu47lho4), CC BY 4.0）から `measured.npz`/`psfs_measured.tif` を取得でき次第。青 470 nm 欠測と 500–525 nm 不良、HAIP がレンズ単体でない点、Imatest 0.391% が別機種である点は、実機検証では同一光学系の波長別 PSF・迷光・画角を要する制約として残る。

---

## 5. 再現コマンドと現行フック

camera-research 側（本リポジトリ、ビルド済み `build/pwm`）:

```sh
cmake --build build/pwm --config Release
build\pwm\Release\camera_pwm.exe --test
# 全 *_ok=1。glare black1/white=0.00390961 (0.3910%) g=0.00391 は
# led-research 103 の黒1/白100 = 0.39096% / v=0.00391 と整合する。
build\pwm\Release\camera_pwm.exe --diffraction-report
build\pwm\Release\camera_pwm.exe --spike-report
build\pwm\Release\camera_pwm.exe --mtf-report
build\pwm\Release\camera_pwm.exe --glare-report
build\pwm\Release\camera_pwm.exe --wb-failure
```

led-research 103 側の再現（兄弟 repo `lagmajin/led-research` @b2cb318、実験100 の資産・指定 camera-research コミット `0107c16`・clang++・Mitsuba レンダラが必要。`measure103.py` はデータ再取得時のみで、測定ファイルは実験ディレクトリに同梱）。note.md 記載の PowerShell 手順を引用:

```powershell
$base=@('--globe98','full','--phase95','1','--counter','--design98','--shelf100','fold')
foreach ($k in 'off','on') {
 $extra=@()
 if($k -eq 'on'){$extra=@('--glint103')}
 python renderer/outdoor_neon88.py @base @extra --spp 32 --batch 8 --passes 8 --seed 231001 --output "renderer/output103-$k"
 python renderer/outdoor_neon88.py @base @extra --probe103 --output "renderer/output103-probe-$k"
}
python renderer/bridge103.py
python renderer/camera103.py
python renderer/view103.py
Copy-Item renderer/output103/measurements.json experiments/simulation/103-facets/
python experiments/simulation/103-facets/check.py
```

この led-research 側レンダリング/bridge は重く本リポジトリのビルドではないため、今回実行していない。上記は note.md @b2cb318 に記載された再現手順の記録であり、本メモの camera-research 側の検証は `--test` の実行結果による。

---

## 6. 次の実装単位とブロッカー

- **【実装済み】データ不要コード**: 合成 rank-2 PSF bank + 純 C++17 巡回 Jacobi SVD + 再構成 RMS・一様場/点光源の別フラックス・重心・非負質量・裾/包囲エネルギー・メモリ指標を `--psf-compress-report`/`psf_compress_ok`（既定オフ・既存出力/RNG 不変）で追加した。`--test` 実測: 検出 rank=2、相対 Frobenius RMS が rank1=0.0525 / rank2=3.03e-15、点光源 PSF フラックス誤差 rank2=1.3e-14、重心誤差 1.3e-16、負質量 0、一様場 bilinear 混合の定数画像 dev=0、包囲エネルギー R=2.5px で 元 0.63145 / rank1 0.80077 / rank2 0.63145、全 `*_ok=1`・終了コード 0。MTF50・前景輪郭漏れ・係数の画角/波長/深度補間・計算時間・画像パイプライン接続は、実測データ/画像経路と合わせて拡張する（現状は合成 bank と数値コアの検証）。
- **実測検証（データ依存）**: `measured.npz`/`psfs_measured.tif`（48 点・630/550 nm、青なし）を取得して圧縮率・裾・色ずれを実測。CC BY 4.0 帰属: Zabic et al. (2024), DOI 10.25835/yu47lho4, LUIS。
- **実機光学（Issue #9/#1/#7 と共通）**: 同一レンズの波長別 PSF・迷光・画角データ、多枚レンズ処方/光線経路が必要。広域 veiling 平均は導入済み（`b460bb3`）だが、個別ゴースト/フレア・Fresnel/コーティング・寄与上界・偏心/傾き/公差はレンズデータ前提で未着手。Issue #3/#9/#7/#10 はクローズせず、コミットメッセージは `Refs` にとどめる。

## Sources

- [Scattered Light Correction of HAYABUSA/AMICA Data ... (arXiv:1401.7642)](https://arxiv.org/abs/1401.7642) / [PASJ DOI 10.1093/pasj/psu036](https://doi.org/10.1093/pasj/psu036) — abstract を 2026-12-26 fetch。Tables/式の詳細は Issue #3 コメント報告の二次引用。
- [led-research 103-facets note.md @b2cb318](https://github.com/lagmajin/led-research/blob/b2cb318/experiments/simulation/103-facets/note.md) — 2026-12-26 fetch、一次情報（HAIP 帰属・48点 RMS 2.876/4.593 px・重心/非負/正規化・veiling 0.39096%/v=0.00391・2波長の緑偏色・再現手順）。
- [PSF Estimation Hyperspectral Imaging Data, DOI 10.25835/yu47lho4](https://doi.org/10.25835/yu47lho4)（CC BY 4.0, Zabic et al. 2024, LUIS）/ [data.uni-hannover.de 配布](https://data.uni-hannover.de/dataset/psf-estimation-hyperspectral-imaging-data) / [Nature Sci. Rep. s41598-024-84790-6](https://www.nature.com/articles/s41598-024-84790-6) — データファイルは未ダウンロード、帰属と仕様は 103 note + Issue #3 コメントで確認。
- [Imatest Veiling Glare](https://docs.imatest.com/2020.2/veilingglare) — 0.391% は別機種（Canon EOS 20D, 70mm, F8）。103 note / Issue #9 コメント経由の報告。
- camera-research: Issue #3 コメント 8111335768・8111544674、Issue #9 コメント 8111336120、コミット `b460bb3`（広域 veiling/黒標的）、`9e1d9f9`/`0fd0387`/`8556666`/`748a11e`（回折/MTF/vignetting/歪み）、led-research が include した `0107c16`。
