# NASA High-Speed Common Research Model (CRM-HS)

NASA Common Research Model（CRM）は、遷音速旅客機の空力特性に関する数値流体力学（CFD）の検証を目的として開発された研究用航空機形状である[1]。本リポジトリではNASAが公開するDPW4 v04のSTEPデータ[2]を基に、編集可能な断面モデルを作成した。さらに、ONERAの垂直尾翼CAD[3]を用いて派生形態を作成した。両形態の水平尾翼取付角は0°である。

| ファイル | 構成 | Geom数 | XSec数 |
|---|---|---:|---:|
| [CRM-HS.vsp3](CRM-HS.vsp3) | NASA DPW4 v04形態 | 6 | 105 |
| [CRM-HS-VT.vsp3](CRM-HS-VT.vsp3) | 上記形態に垂直尾翼を追加 | 7 | 109 |

両モデルは幾何形状のサンプルである。形状公差の未達項目が残っており、VSPAEROの実行可能性と空力予測精度は未検証である。

![CRM-HS 上面図](view/CRM-Top.png)

[正面図](view/CRM-Front.png)・[側面図](view/CRM-Left.png)。各図は基本形態（CRM-HS.vsp3）のOpenVSP曲面座標から描画した。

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

基本形態のCADとOpenVSPモデルの機体寸法を示す。OpenVSPの寸法は曲面上の評価点の最大・最小座標から求めた。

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
| 基本形態の合計 | 6 Geom | 105 | |
| Vertical Tail（派生形態のみ） | WING | 4 | 53 |
| 派生形態の合計 | 7 Geom | 109 | |

主翼、水平尾翼、ナセル、パイロンには左右対称設定を適用する。主翼、水平尾翼、パイロンのWing BlendingはOFFとする。ナセルは外面と内部流路を含む環状のSTACKで構成する。垂直尾翼は4断面に共通の代表翼型を用い、翼根前縁の1区間にWing Blendingを適用する。左右対称コピーは生成しない。

空力係数の算出に使用する基準量は第1節の基準翼面積、基準翼幅、基準翼弦長であり、VSP3にはそれぞれ383.6895552 m²、58.7629 m、7.00532 mを設定した。空力モーメントの基準位置（OpenVSPのXcg、Ycg、Zcg）は(33.67786, 0, 4.51993) mとする。

解析対象を選択するため、以下のSetを設定した。

| Set | 構成 |
| --- | --- |
| BODY | 胴体、翼胴フェアリング |
| WB | BODY、主翼 |
| WBT | WB、水平尾翼 |
| WBNP | WB、ナセル、パイロン |
| WBNPH | 全6 Geom |

部品別のSetも設定済みである。派生形態には次のSetを追加した。既存Setの所属部品と空力基準量は両モデルで共通である。

| Set番号 | Set | 構成 |
|---:|---|---|
| 14 | WBTV | WBT、垂直尾翼 |
| 15 | WBNPHV | 全7 Geom |
| 16 | VERTICAL_TAIL | 垂直尾翼 |

垂直尾翼を含む全機を解析対象とする場合はWBNPHVを選択する。

## 3. Tessellation（曲面分割）

主翼の`Tess_W=33`を基準とし、`equalize_vspaero_tessellation()`で各部品の分割を調整した。目標エッジ長は0.331 mである。断面間の分割数`SectTess_U`、周方向の分割数`Tess_W`および必要な端部の分割数を調整し、Clustering Parameters（分割点の集中度）は保持した。派生形態では既存6 Geomの設定を保持し、主翼のW方向エッジ長中央値0.339 mを基準に垂直尾翼だけを調整した。垂直尾翼の`SectTess_U`は11、6、35、`Tess_W`は53である。これらは空力解析に向けた初期分割設定であり、メッシュ収束試験は未実施である。各部品の代表エッジ長と面積・体積の変化は[形状精度の検証](validation/README.md)に示す。

### STL出力時の推奨分割設定

基本形態の交差処理済み表面を生成する場合は、WBNPH（Set 6）を対象にCompGeomによる単一solidのASCII STL出力を使用する。翼胴フェアリングの周方向、ナセルの断面間と周方向を細分化する。その他の分割設定とClustering Parametersは維持する。これらはSTL生成時の設定であり、収録したVSP3の分割値は前段のとおりである。

| 部品 | 保存値 | STL生成時の推奨値 |
|---|---:|---:|
| 翼胴フェアリング `Tess_W` | 49 | 97 |
| ナセル `Tess_W` | 33 | 65 |
| ナセル `SectTess_U` | 各断面間の保存値 | 分割区間数2倍 |

リポジトリルートから次のように実行する。モデル座標の単位はmであり、出力時の単位変換は行わない。

```python
from openvsppy.geometry.AnalysisSTL import vsp_export_stl

regions, summary = vsp_export_stl(
    "examples/models/CRM-HS/CRM-HS.vsp3",
    "results/CRM-HS.stl",
    geom_set=6,
    trim=True,
    multi_solid=False,
    tessellation_scale=1.0,
    tessellation_overrides={
        "Wing-Body Fairing": {"Tess_W": 97},
        "Nacelle": {
            "Tess_W": 65,
            "SectTess_U": {
                1: 5, 2: 11, 3: 13, 4: 13, 5: 3,
                6: 9, 7: 11, 8: 9, 9: 5, 10: 3,
                11: 3, 12: 3, 13: 3,
            },
        },
    },
    max_input_triangles=250_000,
    max_triangles=500_000,
)
```

この条件の実測STLは70,882枚の三角形からなり、基本検査に合格した。VSP外表面候補への面積加重RMS距離は3.016 mm、ナセル流路の9断面での面積相対差の平均は-0.096%（三角形近似した参照曲面との比較）であった。設定と検証値の詳細は[STL検証](validation/stl/README.md)および[利用例Notebook](../../notebooks/stl/example_stl.ipynb)を参照。推奨条件の検証対象は基本形態である。

## 4. 形状精度と利用範囲

基本形態では、公式CAD上の独立評価点（設計候補の選定に使用していない点）27,906点から対応するOpenVSP曲面までの距離が全6部品で設定公差内であった。パイロンの追加評価3,119点では下部3点が最大距離公差30 mmを超過し、最大距離は32.164 mmである。OpenVSP曲面からCADへの距離では、フェアリングとパイロンの接合部で部品単体の公差超過が残る。全長と水平尾翼幅の評価点から求めた寸法も設定公差を超過している。

垂直尾翼では、CADとの面積加重RMS距離が全域で0.481 mm（CADからOpenVSP）、0.482 mm（OpenVSPからCAD）であり、設定公差5 mmを満たした。翼端キャップの局所RMSはそれぞれ7.311 mm、7.228 mmで、公差を超過した。独立再構成との最大座標差は0.235 nmである。全機統合後もこの座標精度を維持し、翼根閉鎖面の内外判定8,241点とCompGeom 9ケースの検査条件を満たした。

両形態とも、既知の形状差を記録した幾何形状のサンプルとして配置した。有限個の評価点による形状・接合評価であり、連続曲面の厳密な閉鎖性や全機表面の最大距離は未検証である。評価方法、公差、測定結果は[形状精度の検証](validation/README.md)を参照。

## 5. 再生成と関連資料

基本形態の最終設計データは`data/`、垂直尾翼の設計データと独立参照座標は`vertical_tail/`に収録した。[再生成・検証手順](../../../tools/crm_hs/README.md)、[垂直尾翼の検証・統合手順](../../../tools/crm_hs/vertical_tail/README.md)、[開発経緯](../../../docs/CRM_HS_DEVELOPMENT.md)、[CADからのモデル構築方法](../../../docs/CAD_TO_VSP.md)を参照。

## 参考文献

[1] J. C. Vassberg, M. A. DeHaan, S. M. Rivers, R. A. Wahls, “Development of a Common Research Model for Applied CFD Validation Studies,” AIAA 2008-6919, 2008, https://doi.org/10.2514/6.2008-6919.

[2] NASA, [High Speed CRM Geometry](https://www.nasa.gov/common_research_model/high-speed-crm/geometry/), DPW4 v04 `DPW4_wbt_ih+0_n+p_v04.stp`.

[3] ONERA, 垂直尾翼のCAD形状, `VTP_Shape_LRM.igs`（`LRM-CAD-Files.zip`収録）. https://www.nasa.gov/wp-content/uploads/2014/11/LRM-CAD-Files.zip
