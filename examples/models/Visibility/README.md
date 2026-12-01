# Visibility サンプルモデル

従来の3モデルはWindows上のOpenVSP 3.50.5で生成・保存・再読込済みです。v20261128.2ログZIPから回収した実ファイルをそのまま維持しています。モデル生成スクリプトは撤去済みです。

| ファイル | 寸法・構成 | 確認状況 |
|---|---|---|
| Visibility_Basic.vsp3 | Target R=1, L=.5; Occluder x=-3..-2.5, y=.75, z=.30, R=1 | 点の座標系・状態復元を確認済み |
| Visibility_StraightDuct.vsp3 | Body x=0..4, R=2; Duct x=-.25..3, R=1, Negative Volume | CSG面積・体積、点の主要領域は理論に近い。極付近に偽可視領域。Look At 0°に誤判定 |
| Visibility_Engine.vsp3 | Body と Flowthrough Stack、Inlet Face x=3、Inlet Lip x=-.25、TO_FACE_NEG_ONLY | SS_LINEのタグ面積は確認済み。Look At正面で誤判定 |

From Pointは全ポリゴンをそのまま返します。微小な偽可視領域が存在するため、完全遮蔽の判定を保証しません。`Poly_Visible` は境界種別であり、領域の存在判定ではありません。`Num_Polygons` や `Visible_Solid_Angle` のゼロ／非ゼロだけで完全遮蔽を保証できません。**WARNING: Look Atは実験的機能です。** 定量評価に信頼性が必要な場合には使用しないでください。全呼び出しでWARNINGが出ます。

EngineのRollU後はFan CapがUmin側で、元U=5/6とLTを使用します。Wetted Area and VolumeではFanFaceのTheo/Wet面積3.14056658を確認しました。生成後U01とは区別します。タグID欠損を面積0とはみなしません。

## 利用方法

[利用例Notebook](../../notebooks/visibility/example_visibility.ipynb) をOpenVSP 3.50.5対応のPython環境で開きます。モデルは再生成不要です。

| モデル | Primary Set | 点解析の評価点（モデル単位） |
|---|---|---|
| Basic | OccluderOnly (4) | (-0.01, 0, 0) |
| StraightDuct | Visibility (3) | (2.999, 0, 0) |
| Engine | Visibility (3) | (2.999, 0, 0) |
| Nacelle | Visibility (3) | (1.299, 0, 0) |

点は面上ではなく自由空間側に配置します。Notebookの `model_name` を選ぶと、対応する評価点とSetが設定されます。Look Atは実験的機能として任意に実行する例を収録しています。元モデルは書き換えません。旧一時診断は撤去済みです。v20261201.2で多点解析用の恒久試験を追加しました。過去の条件・結果と未検証事項は[VERIFICATION](../../../docs/VERIFICATION.md)を参照してください。

## 汎用ナセル（v20261128.10 正式収録）

`Visibility_Nacelle.vsp3` は民間輸送機用高バイパス比ターボファンを模した軸対称の応用例。特定実機の寸法や空力最適設計ではない。v20261128.9のWindows/OpenVSP 3.50.5で生成・再読込・診断したFine候補をバイト単位でそのまま採用した。既存3モデルも変更していない。

| 項目 | 設定 |
|---|---|
| Geom | `Nacelle`、単一正のStack、`STACK_LOOP`、Inlet + Outlet / Flowthrough |
| Representation | 前後 `ENGINE_MODE_TO_FACE`（貫通流路でない） |
| 寸法（m想定） | 全長3.60、最大外径2.50、ファン直径2.00、縮流比1.20 |
| Stations | Inlet Lip X=0、Throat X=0.26、Inlet Face X=1.30、Outlet Face X=3.15、Outlet Lip X=3.60 |
| 元断面数 | 24（ループ終端の重複断面を含む） |
| Tessellation | Tess_W=129、Tess_U=17、SectTess_U=17 |
| ファン面 | SS_LINE `FanFace`、元U=15/23、LT。再読込後のTheo/Wet面積3.140566582 m² |
| Set・点 | `Visibility` (3)、(1.299, 0, 0) |

リップ、縮流部、ディフューザ、滑らかな外形、簡略化した排気側凹部を表現する。スピナー、ファンブレード、コア/バイパス分離、パイロン、全機形状は省略。評価点からの前方可視立体角1.182618472 sr、全方向1.182697194 sr（極付近の偽可視4領域を含む）。実測半径分布からの参照値1.182965637 srに対する前方誤差−0.02935%。前方値は診断用であり、公開関数は全方向の生結果を返す。Look Atはこのモデルで未検証・Experimentalのまま。

生成・診断スクリプトは撤去済みで再生成不要。実測・採用根拠とSHA-256は [VERIFICATION](../../../docs/VERIFICATION.md)、設計根拠は [THEORY](../../../docs/THEORY.md) を参照。

## 多点From Point（v20261201.2）

StraightDuct / Engine はファン中心 (3,0,0)、Nacelleは (1.3,0,0)、いずれも公称半径1、自由空間側 −X へのオフセット0.001をNotebookの初期設定とする。Basicは円形ファン面の例の対象外。既存VSP3は変更しない。評価点が自由空間内にあることはモデル側の前提であり、自動保証しない。

Notebookの `run_multi_point=True` で実行、`n_points=16` から開始して64/128点に増加可能。中心点結果は任意の比較表示。`resume=True` はモデル・対象・点列が同一の場合だけ使用する。`results/` に点別JSONと全点成功時のCSVを保存する。面上の点オフセット・サンプリング誤差・既存偽可視領域・ネイティブメモリ残存の影響は未解決。多点のネイティブ精度は未検証であり、完全遮蔽の保証や安全判定には使用しない。
