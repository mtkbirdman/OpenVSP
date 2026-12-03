# NASA High-Speed Common Research Model (CRM-HS)

NASA Common Research Model（CRM）は、遷音速旅客機の空力特性に関する数値流体力学（CFD）の検証を目的として開発された研究用航空機形状である[1]。本モデルはNASAが公開するDPW4 v04のSTEPデータ[2]を基に、主翼、胴体、翼胴フェアリング、水平尾翼、ナセル、パイロンをOpenVSP上で編集可能な断面モデルとして再現したものである。水平尾翼取付角は0°で、垂直尾翼を含まない形態を対象とする。

![CRM-HS 上面図](view/CRM-Top.png)

[正面図](view/CRM-Front.png)・[側面図](view/CRM-Left.png)。各図はOpenVSPの曲面座標から描画した。

## 1. 主要諸元

CRMの主翼設計諸元と空力設計条件を示す（文献[1]の第2節およびTable 1）。面積と長さは原典の値をSI単位に換算した。基準翼面積にはWimpress法による翼面積を用いる。

| 項目 | 記号 | 値 |
| --- | --- | ---: |
| 基準翼面積 | $S_{ref}$ | 383.690 m² |
| 台形翼面積 | | 371.612 m² |
| 基準翼幅 | $b_{ref}$ | 58.763 m |
| 基準翼弦長 | $c_{ref}$ | 7.005 m |
| アスペクト比 | $AR$ | 9.0 |
| テーパー比 | $\lambda$ | 0.275 |
| 25%翼弦後退角 | | 35° |
| 設計巡航マッハ数 | $M$ | 0.85 |
| 設計揚力係数 | $C_L$ | 0.50 |
| 基準翼弦長レイノルズ数 | $Re$ | 4.0 × 10⁷ |

使用したCADとOpenVSPモデルの機体寸法を示す。OpenVSPの寸法は曲面上の評価点の最大・最小座標から求めた。

| 項目 | CAD (m) | OpenVSP (m) |
| --- | ---: | ---: |
| 全長 | 64.362 | 64.348 |
| 全幅 | 58.920 | 58.920 |
| 全高 | 8.781 | 8.781 |
| 水平尾翼幅 | 21.444 | 21.422 |

## 2. OpenVSPモデルの仕様

[CRM-HS.vsp3](CRM-HS.vsp3) はOpenVSP 3.50.5で生成・検証した。座標系はNASA CADに合わせ、Xを後方、Yを右舷、Zを上方とし、長さの単位はmとする。機体を構成する形状要素（Geom）と断面（XSec）を以下に示す。

| Geom名 | Geom Type | XSec数 | Tess_W |
| --- | --- | ---: | ---: |
| Main Wing | WING | 28 | 33 |
| Horizontal Tail | WING | 11 | 25 |
| Fuselage | FUSELAGE | 16 | 65 |
| Wing-Body Fairing | FUSELAGE | 15 | 49 |
| Nacelle | STACK | 14 | 33 |
| Pylon | WING | 21 | 25 |
| 合計 | 6 Geom | 105 | |

主翼、水平尾翼、ナセル、パイロンには左右対称設定を適用する。主翼、水平尾翼、パイロンのWing BlendingはOFFとする。ナセルは外面と内部流路を含む環状のSTACKで構成する。

空力係数の算出に使用する基準量は第1節の基準翼面積、基準翼幅、基準翼弦長であり、VSP3にはそれぞれ383.6895552 m²、58.7629 m、7.00532 mを設定した。空力モーメントの基準位置（OpenVSPのXcg、Ycg、Zcg）は(33.67786, 0, 4.51993) mとする。

解析対象を選択するため、以下のSetを設定した。

| Set | 構成 |
| --- | --- |
| BODY | 胴体、翼胴フェアリング |
| WB | BODY、主翼 |
| WBT | WB、水平尾翼 |
| WBNP | WB、ナセル、パイロン |
| WBNPH | 全6 Geom |

部品別のSetも設定済みである。

## 3. Tessellation（曲面分割）

主翼の`Tess_W=33`を基準とし、`equalize_vspaero_tessellation()`で各部品の分割を調整した。目標エッジ長は0.331 mである。断面間の分割数`SectTess_U`、周方向の分割数`Tess_W`および必要な端部の分割数を調整し、Clustering Parameters（分割点の集中度）は保持した。各部品の代表エッジ長と面積・体積の変化は[形状精度の検証](validation/README.md)に示す。

## 4. 形状精度と利用範囲

公式CAD上の独立評価点（設計候補の選定に使用していない点）27,906点から対応するOpenVSP曲面までの距離は全6部品で設定公差内であった。パイロンの追加評価3,119点では下部3点が最大距離公差30 mmを超過し、最大距離は32.164 mmである。OpenVSP曲面からCADへの距離では、フェアリングとパイロンの接合部で部品単体の公差超過が残る。全長と水平尾翼幅の評価点から求めた寸法も設定公差を超過している。全機表面への厳密な距離と連続曲面上の寸法の精密測定は未検証である。

本モデルは幾何形状のサンプルであり、VSPAEROの実行可能性、空力係数の予測精度は未検証である。評価方法、公差、測定結果の詳細は[形状精度の検証](validation/README.md)を参照。

## 5. 再生成と関連資料

最終設計データは`data/`に収録した。[再生成・検証手順](../../../tools/crm_hs/README.md)、[開発経緯](../../../docs/CRM_HS_DEVELOPMENT.md)、[CADからのモデル構築方法](../../../docs/CAD_TO_VSP.md)を参照。

## 6. ONERA垂直尾翼の派生形態

`vertical_tail/` に4設計断面、1代表翼型、1前縁Blending区間、2 Strengthの固定設計と独立参照座標を収録した。単体ネイティブ同等性は最大座標差0.235 nmで合格した。CAD全域の面積加重RMSは正逆0.481/0.482 mm、翼端局所RMSは7.311/7.228 mmであり、5 mmの局所公差には不適合である。[単体の受入記録](validation/vertical_tail/acceptance.json)を参照。

既存 `CRM-HS.vsp3` は6 Geomのまま維持する。派生形態 `CRM-HS-VT.vsp3`（7 Geom、109 XSec）は、[統合手順](../../../tools/crm_hs/vertical_tail/README.md)のネイティブ検証に合格した場合のみ配置する。配置された場合、`validation/integration/manifest.json` がモデルのハッシュと検証記録を示す。Set 14–16にWBTV、WBNPHV、VERTICAL_TAILを追加する。基準量および既存Setを変更しない。翼端局所公差未達はそのまま記録する。VSPAEROの実行可能性と空力予測精度は未検証である。

## 参考文献

[1] J. C. Vassberg, M. A. DeHaan, S. M. Rivers, R. A. Wahls, “Development of a Common Research Model for Applied CFD Validation Studies,” AIAA 2008-6919, 2008, https://doi.org/10.2514/6.2008-6919.

[2] NASA, [High Speed CRM Geometry](https://www.nasa.gov/common_research_model/high-speed-crm/geometry/), DPW4 v04 `DPW4_wbt_ih+0_n+p_v04.stp`.
