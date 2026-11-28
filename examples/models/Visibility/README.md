# Visibility サンプルモデル

3モデルはWindows上のOpenVSP 3.50.5で生成・保存・再読込済みです。v20261128.2ログZIPから回収した実ファイルをそのまま維持しています。モデル生成スクリプトは撤去済みです。

| ファイル | 寸法・構成 | 確認状況 |
|---|---|---|
| Visibility_Basic.vsp3 | Target R=1, L=.5; Occluder x=-3..-2.5, y=.75, z=.30, R=1 | 点の座標系・状態復元を確認済み |
| Visibility_StraightDuct.vsp3 | Body x=0..4, R=2; Duct x=-.25..3, R=1, Negative Volume | CSG面積・体積、点の主要領域は理論に近い。極付近に偽可視領域。Look At 0°に誤判定 |
| Visibility_Engine.vsp3 | Body と Flowthrough Stack、Inlet Face x=3、Inlet Lip x=-.25、TO_FACE_NEG_ONLY | SS_LINEのタグ面積は確認済み。Look At正面で誤判定 |

From Pointは全ポリゴンをそのまま返します。微小な偽可視領域が存在するため、完全遮蔽の判定を保証しません。**WARNING: Look Atは実験的機能です。** 定量評価に信頼性が必要な場合には使用しないでください。全呼び出しでWARNINGが出ます。

EngineのRollU後はFan CapがUmin側で、元U=5/6とLTを使用します。Wetted Area and VolumeではFanFaceのTheo/Wet面積3.14056658を確認しました。生成後U01とは区別します。タグID欠損を面積0とはみなしません。

## 利用方法

[利用例Notebook](../../notebooks/visibility/example_visibility.ipynb) をOpenVSP 3.50.5対応のPython環境で開きます。モデルは再生成不要です。

| モデル | Primary Set | 点解析の評価点（モデル単位） |
|---|---|---|
| Basic | OccluderOnly (4) | (-0.01, 0, 0) |
| StraightDuct | Visibility (3) | (2.999, 0, 0) |
| Engine | Visibility (3) | (2.999, 0, 0) |

点は面上ではなく自由空間側に配置します。Notebookのモデル名と点、Setを変更して利用します。Look Atは実験的機能として任意に実行する例を収録しています。元モデルは書き換えません。一時診断・視認性専用試験は撤去済みです。過去の条件・結果と未検証事項は[VERIFICATION](../../../docs/VERIFICATION.md)を参照してください。
