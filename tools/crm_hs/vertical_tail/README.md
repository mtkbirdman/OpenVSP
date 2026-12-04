# ONERA垂直尾翼の再生成・検証・全機統合

本書では、ONERAの垂直尾翼CAD[1]を基に作成したモデルをOpenVSP 3.50.5で再生成し、基本形態（`CRM-HS.vsp3`）に追加する方法を示す。単体ネイティブ検証および全機統合検証に合格し、垂直尾翼付き派生形態（[CRM-HS-VT.vsp3](../../../examples/models/CRM-HS/CRM-HS-VT.vsp3)）を配置済みである。翼端キャップの局所形状誤差は設定公差を超過している。形状精度と統合結果は[形状精度の検証](../../../examples/models/CRM-HS/validation/README.md)を参照。

## 1. 設計入力

設計候補B4 refinedは4設計断面に共通の代表翼型を用い、翼根前縁の1区間にWing Blendingを適用する構成である。入力データは`examples/models/CRM-HS/vertical_tail/`に収録した。各断面の機体Z座標は7.858433183、8.638553921、9.073、18.420684701848987 mである。翼のローカル+Y軸を機体+Z軸に合わせるため、X_Rel_Rotationを90°とし、左右対称コピーを生成しない。

| 対象 | パラメータ | 値 |
|---|---|---|
| XSec index 1（0始まり） | OutLEMode | BLEND_MATCH_IN_LE_TRAP |
| 同上 | OutLEStrength | 1.1669203464263025 |
| XSec index 2（0始まり） | InLEMode | BLEND_MATCH_OUT_LE_TRAP |
| 同上 | InLEStrength | 0.9525459727383871 |
| その他の前後縁 | Mode | BLEND_FREE |
| 翼根 | Cap | FLAT |
| 翼端 | Cap | ROUND_END_CAP |
| 翼端 | CapUMaxLength | 0.498667714927624 |
| 翼端 | Offset / Strength / SweepFlag | 0 / 1 / 1 |

`manifest.json`に入力ファイルと既存モデルのハッシュを記録した。`native_reference.npz`は独立再構成で得た102,465点の参照座標である。翼型、設計断面およびキャップの値を変更せずに再生成する。

## 2. Windows：単体ネイティブ同等性検証

リポジトリルートで、既存の `vsppytools.3.50.5` 環境を使用する。CADソフト・C++コンパイラ・VSPAERO実行ファイルはこの工程には不要。

```powershell
conda activate vsppytools.3.50.5
$parent = Join-Path $env:LOCALAPPDATA 'OpenVSP\results\crm_hs\vertical_tail'
New-Item -ItemType Directory -Path $parent -Force | Out-Null
$out = Join-Path $parent ('native_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
python -u tools/crm_hs/vertical_tail/verify_native.py --output $out
$code = $LASTEXITCODE
Write-Host "Exit code: $code; output: $out"
```

新規出力ディレクトリはリポジトリ外に指定する。既存ディレクトリへの上書きは行わない。既存正式モデルのハッシュ、固定入力、OpenVSPバージョンを確認し、既存 `build_model.py::build_wing()` によって単体を生成する。最終更新後に有効なパラメータと、保存・再読込後の設定値を照合する。

| 出力 | 内容 |
|---|---|
| `native_equivalence.json` | 工程の状態・実測時間・有効パラメータ・3比較の領域別RMS/P95/最大位置差・最大UV・差分ベクトル |
| `Vertical_Tail_B4_candidate.vsp3` | ネイティブ生成済み単体候補（保存工程まで完了した場合） |
| `native_before.npz` | 保存前の固定UV座標（取得済みの場合） |
| `native_samples.npz` | 保存前後の固定UV座標（再読込測定完了時） |

生成直後と独立再構成、再読込後と独立再構成、再読込後と保存前の三次元位置を、同じ曲面パラメータU、Wで比較する。各比較の全点最大座標差が $10^{-8}$ m以下であれば合格とする。領域境界は隣接する両方の集計に含める。この基準は曲面生成処理の一致を確認するためのものであり、原典CADへの形状忠実度はCAD距離評価で判定する。

終了コード0/PASSEDは全3比較の合格、1/FAILEDは数値不一致、2/ERRORはPythonで検出できたエラー。ネイティブプロセス異常終了時は `RUNNING` のまま残ることがあるので、OSの終了コード・コンソールログと併せて判定する。数値比較の合否は `native_equivalence.json` で確認する。結果ZIPには出力ディレクトリ全体とコンソールログを含めること。

## 3. 独立再構成の再実行（必要時）

Linuxでの例（C++17対応g++、NumPy、SciPy、配布されたOpenVSP 3.50.5ソースZIP[2]）。既存再構成のライブラリ準備処理を共用する。

```sh
python tools/crm_hs/vertical_tail/independent_reference.py --openvsp-source /path/to/OpenVSP-OpenVSP_3.50.5.zip --output /tmp/crm-vt-replay
```

既存参照データを更新せず、新規座標と比較JSONを出力する。事前にビルドした実行ファイルを使う場合は `--exe PATH`。`wing_blend.cpp` は同一翼型、捩り角・上反角0°、前縁のみのBlendingに限定したソース由来の再構成である。この条件に限定してWingGeomの曲面を再構成する。翼端比較の研究データにはROUND_EXT系も含むが、採用候補はROUNDのみ。

## 4. 全機統合の再実行

単体検証と同じConda環境を用い、リポジトリルートから次のコマンドを実行する。公開済みモデルと検証記録を維持するため、出力先はリポジトリ外の新規ディレクトリとする。

```powershell
conda activate vsppytools.3.50.5
$parent = Join-Path $env:LOCALAPPDATA 'OpenVSP\results\crm_hs\vertical_tail'
New-Item -ItemType Directory -Path $parent -Force | Out-Null
$out = Join-Path $parent ('integration_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
python -u tools/crm_hs/vertical_tail/integrate_model.py --output $out
$code = $LASTEXITCODE
Write-Host "Exit code: $code; output: $out"
```

既存VSP3に垂直尾翼を追加し、Set 14～16（WBTV、WBNPHV、VERTICAL_TAIL）を設定する。既存6 Geomの曲面座標・パラメータ・Tessellation・既存Set・空力基準量とソルバーのSet設定は保持する。

主翼のW方向代表エッジ長に基づき垂直尾翼だけの分割数を初期設定する。SectTess_Uの下限を6、Tess_Wを33以上1001以下の $4k+1$（算出値以上の最小許容値）とし、キャップとClustering Parametersを保持する。空力メッシュの収束性は別途ソルバーで検証する。

翼根閉鎖面の8,241点に対し、胴体の内外判定と最近接距離計算を行う。外部判定で距離1 µm超の点がある場合は不合格とする。CompGeomでは単体、翼胴、水平尾翼との組合せ、WBTV、WBNPH、WBNPHV、元モデルWBNPHの計9ケースを測定する。開曲面の除去は不合格とし、結合は既存正式モデルの保存済み結果と対象部品名および個数が一致する場合に許容する。垂直尾翼に由来する結合は不合格である。

単体と組合せの濡れ体積の差から重なり体積を推定する。数値判定幅は0.001 m³と小さい方の単体体積の0.01%のうち大きい方とする。胴体との重なり体積は判定幅を超える正の値、水平尾翼との重なり体積の絶対値は判定幅以下を要求する。これらの検査は有限個のサンプルと離散曲面を用いた接合・交差評価であり、連続曲面の厳密な閉鎖性は未検証である。

| 出力 | 内容 |
|---|---|
| `CRM-HS-VT.vsp3` | 統合後の候補モデル |
| `integration.json` | 各工程の実行時間、座標・設定値・接合・CompGeomの検査結果 |
| `root_contact.npz` | 翼根閉鎖面の評価座標と内外判定 |
| `tail_samples.npz` | 垂直尾翼の保存前後の固定UV座標 |
| `compgeom_*.csv` | 各ケースの面積・体積等 |

終了コードは0が合格、1が検査不合格、2が処理エラーである。公開済みの派生モデルと検証データは[統合マニフェスト](../../../examples/models/CRM-HS/validation/integration/manifest.json)に記録した。`publish_model.py --output PATH`は、全統合条件に合格した候補を初回配置するための処理であり、配置先が既に存在する場合は停止する。通常の再検証では実行しない。

## Appendix A：開発時の検証経緯

| リポジトリ版 | 検証・修正内容 |
|---|---|
| v20261203.2 | 8件の新規オフライン試験（モック2件を含む）、全204件合格・38件選択除外。公式ソースから再計算した参照座標102,465点と既存6 Geomの69,561点は保存済み参照座標と全点一致 |
| v20261203.3 | 改訂済み文書との統合、Windows単体検証でBlending区間の最大座標差18.713 nmを検出 |
| v20261203.4 | 第2断面の前後縁Z座標差約1 nmを独立再構成側で整合化。入力差が10 nmを超える場合はエラー。全102,465点の最大座標差0.235 nm、保存前後差0 m。Windows単体検証合格 |
| v20261203.5 | 既存6 Geomを保持した全機統合処理を実装。Windows試験ではTess_Wの要求値51が53に補正され停止 |
| v20261203.6 | OpenVSP 3.50.5のLimIntParm(4,1)の制約への対応、CompGeomの結合対象の照合、例外時の記録を修正。Windows全機統合検証合格・正式配置 |

v20261203.4で再生成した独立参照座標については、先にv20261203.3のWindows実測データを再評価した。保存前・再読込後ともに最大座標差は $2.34614105920633\times10^{-10}$ m、保存前後差は0 mであった。元の実測ZIPのハッシュと比較結果は`examples/models/CRM-HS/vertical_tail/offline_verification.json`に記録した。その後、v20261203.4のWindows新規実行で同じ公差に適合した。初期の翼端キャップ研究で得た局所RMS（5.994 mm、6.827 mm）に対し、最終CAD評価では評価点と距離計算を更新した。採用判断には[最終受入記録](../../../examples/models/CRM-HS/validation/vertical_tail/acceptance.json)を用いる。

開発中の配布ZIPには更新用`apply_and_verify.py`を含めていた。この処理は各版の更新前状態を照合し、回帰試験、Git反映、ネイティブ検証、結果ZIPの保存を行う。v20261203.5以降の`--publish`は初回配置用、`--push`はリモートへの反映用である。現行の再生成手順は第2～4節に示す。

## 参考文献

[1] ONERA, 垂直尾翼のCAD形状, `VTP_Shape_LRM.igs`（`LRM-CAD-Files.zip`収録）. https://www.nasa.gov/wp-content/uploads/2014/11/LRM-CAD-Files.zip

[2] OpenVSP, [3.50.5 source code](https://github.com/OpenVSP/OpenVSP/tree/OpenVSP_3.50.5), including Code-Eli and Eigen.
