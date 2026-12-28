# MLIP バックエンド

ML 領域を計算するバックエンドの選び方と、バックエンドごとのインストール、モデル名、精度、再現性の設定、Hessian の計算方式をまとめたページです。デフォルトのバックエンドは **UMA**（Meta の Universal Models for Atoms）で、`-b/--backend` で **ORB**、**MACE**、**AIMNet2** も選べます。4 つとも機械学習原子間ポテンシャル（MLIP）です。どのバックエンドを選んでも、MM 領域は Amber のトポロジー（`--parm7`）で計算し、2 つを ONIOM で合わせます。

## バックエンドごとの特性

バックエンドは、ML/MM の計算を行うどのコマンドでも `-b/--backend` で選ぶか、YAML の `calc.backend` で設定します。

```bash
# UMA（デフォルト）
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0

# ORB
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -b orb

# MACE
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -b mace

# AIMNet2
mlmm opt -i complex.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -b aimnet2
```

| バックエンド | インストール | モデル名 | `--precision` |
|---------|---------|------------------|------------------|
| `uma` | `pip install mlmm-toolkit`（`fairchem-core` は本体の依存）＋ [Hugging Face へのログイン](installation.md) または {ref}`共有ディレクトリの重み <ja-backends-shared-model-dir>` | `uma-s-1p2p1`（デフォルト）/ `uma-s-1p2p1-ft-d4rev` / `uma-s-1p2` / `uma-m-1p1` | `tf32` / `fp32` / `fp64` |
| `orb` | 別の Python 3.12 の環境で `pip uninstall fairchem-core && pip install orb-models`（UMA は元の環境で使います） | `orbmol-v2`（デフォルト）/ `orb_v3_conservative_omol`（エネルギーの勾配から力を求める conservative モデルのみ） | `tf32` / `fp32` / `fp64` |
| `mace` | 専用の環境で `pip uninstall fairchem-core && pip install mace-torch`（この環境では UMA は動きません） | `MACE-OMOL-0`（デフォルト）/ `MACE-POLAR-1-S` / `-M` / `-L` | `fp32` / `fp64` |
| `aimnet2` | `pip install "mlmm-toolkit[aimnet]"` | `aimnet2`（デフォルト）/ `aimnet2-2025` / `aimnet2-nse` / `aimnet2-pd` | `fp32` のみ |

`--backend-model NAME` は、選んだ `--backend` のモデルを替えます（例：`--backend uma --backend-model uma-m-1p1`）。`-b dft` を付けると ML 領域を [DFT](#dftmm-バックエンド) で計算でき、`--calc-file` で {ref}`任意の ASE calculator <ja-backends-custom-calculator>` を使えます。

表のモデルについての注意：

- `uma-s-1p2p1-ft-d4rev`：UMA-S-1.2.1 を OMol25 の約 400 万構造で ωB97M-D4rev に fine-tune したモデルです。分散力を含むので、分散補正を足さないでください。タスクは `omol` だけで、孤立原子の参照エネルギーはありません。fairchem-core 2.24 以上が要ります。
- `orbmol-v2`（デフォルト、OrbMol-v2）：全電荷とスピン多重度を受け取る conservative モデルで、原子ごとに学習する電荷と長距離の Coulomb 項を加え、OMol25 と OPoly26（ωB97M-V/def2-TZVPD）で学習しています。`--backend-model orb_v3_conservative_omol` で OrbMol-v1 を使えます。
- `MACE-POLAR-1-S`・`-M`・`-L`：OMol25（ωB97M-V）で学習し、学習した電荷とスピンの密度から長距離の静電相互作用を計算するモデルで、どの全電荷とスピンでも使えます。`pip install 'mace-torch[polar]>=0.3.17'` が要ります（graph-longrange 0.4.4 以上も入ります）。
- AIMNet2：`aimnet2`（デフォルト、wB97M-D3）、`aimnet2-2025`（改良した B97-3c）、`aimnet2-pd`（CPCM（THF）の溶媒をモデルに含む B97-3c。Pd を扱えます）は閉殻だけです。`aimnet2-nse`（wB97M-D3）は開殻の系を扱えるので、多重度を `-m` で指定してください。

実行時には、読み込むバックエンドとモデルが `[backend] Preparing MLIP model (UMA / UMA-S-1.2.1 (OMol))...` のように表示され、[JSON の出力](json-output.md#共通エンベロープ)の `mlip_backend`・`mlip_model`・`mlip_precision` に記録されます。

(ja-backends-shared-model-dir)=
### 共有ディレクトリの重み（`MLMM_MODEL_DIR`）

各バックエンドは、初回の使用時に重みをユーザーのキャッシュにダウンロードします。UMA ではそのために Hugging Face へのログインが要ります。重みがすでに共有ディレクトリにあるときは、`MLMM_MODEL_DIR` にそのディレクトリを設定してください。各ユーザーはダウンロードもログインもせずに、そこから重みを読み込めます:

```bash
export MLMM_MODEL_DIR=/shared/mlip-weights
```

バックエンド `uma`・`orb`・`mace`・`aimnet2` のモデルについて、mlmm は `$MLMM_MODEL_DIR/<backend>/<file>` を探し、なければ `$MLMM_MODEL_DIR/<file>` を探します。`<file>` はバックエンドがダウンロードするファイルの名前（ダウンロードの URL の末尾）です。`MLMM_MODEL_DIR` には `:` で区切って複数のディレクトリを書け、ファイルが最初に見つかったものを使います。どこにもファイルがないモデルは従来どおりダウンロードし、存在しないディレクトリは警告を出して飛ばします。たとえば次のように置きます:

```text
/shared/mlip-weights/
├── uma/uma-s-1p2p1.pt
├── uma/references/iso_atom_elem_refs.yaml
├── uma/references/form_elem_refs.yaml
├── orb/orbmol-v2-teqabfhg-20260523.ckpt
├── mace/MACE-omol-0-extra-large-1024.model
└── aimnet2/aimnet2_wb97m_d3_0.pt
```

| バックエンド | ファイル名 | ダウンロード元 |
|---------|------------|------------------------|
| `uma` | `checkpoints/` にある名前のまま（`uma-s-1p2p1.pt`、`uma-m-1p1.pt` など） | <https://huggingface.co/facebook/UMA>（ライセンスへの同意とログインが要ります） |
| `orb` | orb-models の読み込み関数の `weights_path` の URL の末尾（`orbmol-v2-teqabfhg-20260523.ckpt`、`orb-v3-conservative-omol-20250820.ckpt`） | `https://orbitalmaterials-public-models.s3.us-west-1.amazonaws.com/forcefields/<file>` |
| `mace` | `MACE-omol-0-extra-large-1024.model`、`MACE-POLAR-1-S.model`・`-M`・`-L`、`MACE-OFF23_small.model`・`_medium`・`_large` | <https://github.com/ACEsuit/mace-foundations/releases>（MACE-OFF23 は <https://github.com/ACEsuit/mace-off>） |
| `aimnet2` | `aimnet2_wb97m_d3_0.pt`（`aimnet2`）、`aimnet2_2025_b973c_d3_0.pt`（`aimnet2-2025`）、`aimnet2nse_wb97m_0.pt`（`aimnet2-nse`）、`aimnet2-pd_0.pt`（`aimnet2-pd`） | `https://storage.googleapis.com/aimnetcentral/aimnet2v2/AIMNet2/<file>`（`AIMNet2/` の部分は、`aimnet2-nse` では `AIMNet2NSE/`、`aimnet2-pd` では `AIMNet2Pd/`） |

UMA では、同じ Hugging Face のリポジトリの `references/iso_atom_elem_refs.yaml` と `references/form_elem_refs.yaml` も、checkpoint と同じ場所の `references/` に置いてください。ないときは警告を出して計算を続けます。この参照エネルギーが要るのは、ML 領域が 1 原子のときだけです。

重みをディレクトリから読み込むと、`Preparing MLIP model` の行のあとに `[backend] Using local weights: <path>` と表示されます。`MLMM_MODEL_DIR` を設定していてもディレクトリにファイルがなければ、`[backend] <file> is not in MLMM_MODEL_DIR; the backend loads its own download.` と表示されます。出力と JSON の出力に記録されるモデル名は変わりません。重みには配布元のライセンスがそのまま適用されるので、共有はそのライセンスが認める範囲にとどめてください。

(ja-precision)=
### 精度（precision）

`--precision tf32|fp32|fp64` は MLIP の推論の浮動小数点精度を決めます。`fp32` はどのバックエンドでも IEEE の単精度、`fp64` は倍精度です。`tf32` はテンソルを float32 のまま持ち、NVIDIA の GPU（Ampere 以降。UMA は[使用上の注意点](#使用上の注意点)）で行列積だけを TF32 で計算します。速くなる代わりに精度が下がります。`all` では、TS 最適化・IRC・端点の最適化・freq の精度を `--precision-post` で決め、指定しなければ `--precision` に従います。`--precision` を指定しないときは、バックエンドごとのデフォルト値を使います。

| バックエンド | `--precision` なし | `--precision fp64` | `--precision tf32` |
|---------|------|------|------|
| `uma` | fp32（インストールした fairchem-core の既定によらず、TF32 を使わない IEEE の FP32） | 使えます | 使えます |
| `orb` | fp64 | 使えます | 使えます（`float32-high`） |
| `mace` | fp64 | 使えます | エラー |
| `aimnet2` | fp32（精度の設定がなく、`--precision fp32` を指定しても何も変わりません） | エラー | エラー |
| `custom`（`--calc-file`） | calculator 自身の設定 | エラー（`--precision fp32` もエラー） | エラー |

どの値を選ぶかは目的で決めます。

| 目的 | 推奨 | 理由 |
| --- | --- | --- |
| 通常の計算 | 指定しない | 上のデフォルト値（UMA・AIMNet2 は fp32、ORB・MACE は fp64）のままにします。 |
| 速さを優先するスクリーニング | 必要なときだけ `--precision tf32`（UMA・ORB）か `fp32`（ORB・MACE） | どちらも精度が下がります（[使用上の注意点](#使用上の注意点)）。 |
| 最終の TS と Hessian | 指定しない。UMA で n_imag ≥ 2 のときは `--precision fp64` と比べる（{ref}`tsopt <ja-wrong-imaginary-mode-count>`） | 精度によらず、`tsopt` の最後の Hessian で n_imag を確かめ、IRC と端点の最適化で TS が狙った R と P をつなぐことを確かめます。 |

fp64 は次のように指定します。

```bash
mlmm tsopt -i ts.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 --precision fp64
mlmm freq  -i opt.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 --precision fp64
mlmm irc   -i ts.pdb --parm7 real.parm7 --model-pdb ml_region.pdb -q 0 -m 1 --precision fp64
```

YAML では次のように書きます。

```yaml
calc:
 precision: fp64
```

## 決定論的実行と再現性

`--deterministic` を付けると、同じソフトウェアと GPU で、同じ入力から同じ結果が得られます。付けないと、同じ入力を GPU で 2 回計算しても、最後の桁が違うことがあります。

```bash
mlmm opt -i complex.pdb --parm7 enzyme.parm7 --model-pdb ml_region.pdb -q 0 --deterministic
mlmm all -i r_complex.pdb p_complex.pdb -c PRE -q -1 --deterministic
```

| ML バックエンド | `--deterministic` |
|---|---|
| `uma` | `--uma-workers 1` が必要です |
| `orb` / `mace` | PyTorch の決定論的モードは有効になります。インストールした版で 2 回の計算が一致するか確かめてください |
| `aimnet2` | **非対応**：エラーで止まります（[使用上の注意点](#使用上の注意点)） |
| `custom`（`--calc-file`） | **非対応**：エラーで止まります。渡された calculator は mlmm-toolkit の制御の外にあるためです |

## ワーカーと Hessian の計算方式

`--uma-workers N`（デフォルト 1）は UMA の予測器を N 個並列に動かし（`pip install "fairchem-core[ray]"` が要ります）、`--uma-workers-per-node`（デフォルト 1）はそのうち 1 ノードで動かす数を決めます。どちらのフラグも `opt`、`tsopt`、`freq`、`irc`、`sp`、`all`、`path-opt`、`path-search`、`scan`、`scan2d`、`scan3d` にあります。ほかのバックエンドは、警告を出してこれらを無視します。HPC のジョブのテンプレートは [デバイス設定 & HPC セットアップ](device-hpc.md) にあります。

### Hessian の計算方式

`--hessian-calc-mode` で、ML 領域の Hessian の計算方式を選びます。このフラグは `freq`、`irc`、`tsopt`、`sp`、`all` にあり、YAML では `calc.hessian_calc_mode` です。`FiniteDifference`（デフォルト）は力の中心差分を取り、`Analytical` はバックエンドの自動微分またはネイティブの Hessian を使います。UMA（ワーカー 1 つのとき）、ORB、MACE、AIMNet2 はインストールした版が対応していれば解析 Hessian を計算でき、DFT のバックエンドも `--embedcharge` なしなら計算できます。自作の calculator は `FiniteDifference` だけに対応します。選んだバックエンドで解析 Hessian が使えないときは、エラーで止まります。[Hessian の MM の部分](mlmm-calc.md)は別に設定します。

GPU では、UMA とバッチ推論に対応した ORB が差分 Hessian の変位をまとめて評価します。一度に評価する構造数は、通常は GPU の空きメモリから決めます。`--deterministic` では、GPU の総メモリの 80% から Hessian 計算前にプロセスが予約したメモリを引いた容量を使います。メモリ不足で構造数を減らす場合、`--deterministic` では Hessian の列の分け方が実行間で変わり得ることを警告します。CPU、複数ワーカーの UMA、UMA の `tf32`、UMA の単原子計算では逐次評価します。

UMA と ORB のモデルは、`--compile` か `calc.compile_model: true` を指定した場合だけコンパイルします。コンパイルすると、初回の評価に時間がかかり、以降の評価が速くなります。解析 Hessian と UMA の 1 ワーカーの `tf32` では、コンパイル済みのモデルを使いません。CPU で C++ コンパイラが見つからない場合、`--compile` は案内を表示して停止します。

## 静電埋め込み

`--embedcharge`を付けると、ONIOM-EEの形でMM電荷を高レベル計算に取り込みます。電荷の扱い方は、バックエンドごとに決まります。OpenMM で静電埋め込みを使うには、仮想サイトを含まないトポロジーが必要です。

- **MLIP**：MM点電荷からの静電効果をxTB計算レベルで補正します。
- **MACE-POLAR**：MM電荷による分極と静電相互作用をMACE-POLAR自身で計算します。xTBは不要です。このモデルは電荷を幅1.5 Å のGauss関数でぼかして扱うため、約5 Å 以内の相互作用は点電荷どうしの場合より弱くなります。この近距離での差は力場の値で補います。
- **DFT**：PySCFのHamiltonianにMM点電荷を直接含めます。
- **自作の calculator**（`--calc-file`）：ASE の `embed()` を持つ calculator は自身の静電埋め込みを使い、持たないものは xTB で補正します。[自作モデルの静電埋め込み](#自作モデルの静電埋め込み) を参照してください。

静電埋め込みの場合、入力したMM点電荷にもML領域からの力が返り、対応するMM原子に加算されます。

`--embedcharge`を付けない場合、ML領域とMM領域の静電相互作用はMM力場のみで扱われ、MM点電荷によるML領域の分極は高レベル計算に含まれません（[ML/MM計算機](mlmm-calc.md)）。

xTB の補正の Hessian は力の中心差分で求め、MLIP の Hessian に足します。MACE-POLAR は、埋め込みを含む自身の Hessian を、中心差分か、`--hessian-calc-mode Analytical` のときは解析的に求めます。差分で動かす原子は `--embedcharge-hessian` で選びます。`approx`（デフォルト）は ML 原子とリンク水素だけ、`full` は MM の点電荷も動かします。

MACE-POLARではML側・MM側の力をエネルギーから微分し、link Hの力も実原子へ投影します。直接埋め込みには`mace-torch[polar]>=0.3.17`と`graph-longrange>=0.4.4`が必要です。既存の{ref}`MACE用環境 <ja-mace-polar-embedding-install>`で導入してください。

```bash
pip install 'mace-torch[polar]>=0.3.17' 'graph-longrange>=0.4.4'
```

### xTB 静電補正

MACE-POLAR以外のMLIPでは、`E_xTB(ML + link H + MM point charges) - E_xTB(ML + link H)`と、それに対応する力とHessianの差を加えます。xTBにはMLIPと同じML領域とリンク水素を渡します。

## DFT/MM バックエンド

ML/MM の計算を行う 11 のコマンド（`all`、`opt`、`tsopt`、`irc`、`freq`、`scan`、`scan2d`、`scan3d`、`path-opt`、`path-search`、`sp`）は `-b dft --func-basis FUNCTIONAL/BASIS --dft-engine gpu|cpu`（デフォルトは `wb97m-v/def2-svp` と `gpu`）を受け付け、MM 領域は Amber の力場のまま、ML 領域を PySCF/GPU4PySCF で計算します。ポピュレーション解析付きの一点計算には、別の `mlmm dft` コマンドがあります。低メモリモードは [`dft`](dft.md#処理の仕組みと計算仕様) に、CPU のスレッド数とホスト RAM、SCF のチェックポイントは [`all` のオプションの一覧（英語のみ）](../reference/commands/all.md) にあります。

(ja-backends-custom-calculator)=
## カスタムバックエンド — 任意の ASE Calculator を使う（`--calc-file`）

組み込みの MLIP バックエンドのほかに、`--calc-file` で渡した任意の [ASE](https://wiki.fysik.dtu.dk/ase/) Calculator で **ML 領域**を計算できます。mlmm-toolkit 本体を変える必要はありません。ML/MM の ONIOM の ML 側に、GFN-xTB（`tblite` か `xtb-python` 経由）、DFTB+、ORCA、Psi4 など、ASE に対応した計算エンジンをつなげます。受け渡しは標準の ASE Calculator の形（エネルギーは eV、力は eV/Å）です。

ASE Calculator を返す `get_calculator` 関数を持つ Python ファイルを書きます。

```python
# my_calc.py（最小の例）
from ase.calculators.emt import EMT

def get_calculator(charge=0, spin=1, device="auto", **kwargs):
    return EMT()
```

`EMT()` を使いたいエンジンに替えてください（GFN-xTB なら `tblite.ase.TBLite(...)`、DFTB+ の ASE calculator、`ase.calculators.orca.ORCA(...)` など）。このファイルを各コマンドか `all` に渡すと `custom` の ML バックエンドが選ばれ、`--backend` の指定より優先されます。

```bash
mlmm sp    -i complex.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
mlmm opt   -i complex.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
mlmm freq  -i complex.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
mlmm all   -i R.pdb P.pdb --parm7 system.parm7 --model-pdb ml_region.pdb --calc-file my_calc.py -q 0 -m 1
```

- 関数が `charge`・`spin`（多重度。`mult`・`multiplicity` の名前でも渡します）・`device` を引数に持つか、`**kwargs` を持てば、これらが渡されるので、全電荷が要るエンジン（xTB など）も設定できます。関数の名前は `--calc-file-func-name NAME` で変えられ、その名前に Calculator のインスタンスを代入してもかまいません。
- 自作の calculator が計算するのは **ML 領域だけ**です。MM 側は通常どおり `hessian_ff` か OpenMM で計算し、ONIOM の結合も変わりません。Hessian は有限差分で求めるので、`freq` と `tsopt --opt-mode hess` はどのエンジンでも動きます。固定原子の指定も通常どおり有効です。
- `all` と、ML/MM の計算を行う各サブコマンドで使えます。`all` は、calculator を使うすべての段に同じ関数を渡します。独自の `--backend` 名を持つ、インストールできるバックエンドにするときは [開発者向け](#開発者向け) を見てください。

### 自作モデルの静電埋め込み

`--embedcharge` を指定した場合、ASE の QM/MM 用 `embed()` を持つ calculator は自身の方式で静電埋め込みを計算します。`embed()` を持たない calculator には xTB による補正を使います。

```python
class PointCharges:
    def __init__(self, charges):         # MM の電荷（e）
        self.charges = charges

    def set_positions(self, positions):  # MM の位置（Å）。ステップごとに渡される
        self.positions = positions

    def get_forces(self, calculator):    # MM の電荷にかかる力（eV/Å）
        return calculator.point_charge_forces


class MyModel(Calculator):
    implemented_properties = ["energy", "forces"]

    def embed(self, charges):
        self.point_charges = PointCharges(charges)
        return self.point_charges

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        ...  # self.point_charges の場の中でのエネルギーと力
```

- エネルギーには、ML 領域と点電荷の相互作用を含め、点電荷どうしの相互作用は含めません。
- 電荷を Gauss 関数でぼかし、相互作用が erf(r/2σ)/r となるモデルでは、属性 `embedding_smearing_width` に σ（Å）を設定します。MODEL-low でも同じ幅でぼかした電荷を使い、点電荷との近距離での差は力場の値で補います。
- Hessian の ML 領域の寄与は、DFT と同様に、ML 原子と点電荷に働く力の有限差分で求めます。

## Python API

Python では、`MLMMCore` か pysisyphus 用の calculator `mlmm` の `backend` 引数でバックエンドを選びます。クラスと引数、動かせる例は [ML/MM 計算機 › Python API](mlmm-calc.md#python-api) にあります。

## 開発者向け

### バックエンドディスパッチャのパターン

`MLMMCore` は、ML 領域の計算を選んだバックエンドのアダプタに渡し、MM の計算と ONIOM の結合は自身で行います。知らないバックエンド名は `ValueError` になります。mlmm-toolkit に `auto` のバックエンドは無く、各ワークフローはコマンドラインで選んだバックエンドを渡します。

### ファイルマップ

| ファイル | 役割 |
|------|------|
| `mlmm/backends/__init__.py` | `--precision`、`--backend-model`、`--calc-file`、`--uma-workers` を、選んだバックエンドの calculator の設定に変えます |
| `mlmm/backends/mlmm_calc.py` | `MLMMCore`（ML/MM の ONIOM の結合）、`MLMMASECalculator`（ASE）、`mlmm`（pysisyphus の Calculator）、バックエンドごとのアダプタ、有限差分 Hessian の組み立て、単位の変換 |
| `mlmm/backends/pyscf_dft.py` | ML 領域を計算する PySCF/GPU4PySCF の DFT バックエンド。静電埋め込みに対応し、計算のステップの間で SCF の状態を引き継ぎます |

組み込みのバックエンドを独自の `--backend` 名で足すときは、[CONTRIBUTING](https://github.com/t-0hmura/mlmm_toolkit/blob/main/CONTRIBUTING.md) のレシピ 3.2「Add an MLIP backend」に従ってください。

### ML/MM の段での GPU メモリ

ML/MM の段では、選んだ ML バックエンドと Hessian の途中の配列が GPU のメモリを使い、トポロジーの処理と解析的な MM の力場は CPU で動きます。単独の DFT は別の段です。`mlmm/backends/mlmm_calc.py` の有限差分 Hessian のループは、変位の方向を 1 つずつ評価して、同時に行う評価の数を抑えます。まとめて評価する実装に変えるときは、GPU の smoke テストを実行し直して VRAM のピークを確かめてください。各段の実行のあとで calculator を解放するので、後の段が前の段のモデルをメモリに残すことはありません。

### ONIOM の結合と MLIP 単体の違い

`mlmm/backends/mlmm_calc.py` の MLIP のアダプタは **ML 領域だけ**を計算します。減算型の ONIOM のエネルギーの式（`# CHEMISTRY-RULE:1`）、リンク原子の Hessian の射影（`# CHEMISTRY-RULE:2`）、3 層の部分 Hessian の組み立て（`# CHEMISTRY-RULE:8`）は同じファイルにあります。新しい MLIP のバックエンドは ONIOM の結合を知らなくてよく、ML 領域のエネルギー、力、Hessian を正しい単位で返せば足ります。

## 使用上の注意点

- `--precision tf32` と、ORB・MACE の `--precision fp32` はスクリーニング専用です。結果を使う前に n_imag を確かめてください。
- UMA でワーカーが 1 つのとき、`--precision tf32` は FAIR-Chem の UMA Nitro で計算します。fairchem-core 2.27 の Nitro が動くのは `uma-s-1p2p1` とその派生モデル（`uma-s-1p2p1-ft-d4rev` など）を A100・H100・H200・GB200・GB300 の GPU で使うときだけで、それ以外はエラーで止まります。GPU での tf32 の計算では、FAIR-Chem が毎回 `Running in a reduced-precision mode` と出力します。
- AIMNet2 は `--precision fp64` にも `--deterministic` にも対応せず、どちらもエラーで止まります。AIMNet2 はモデルへの入力を float32 にし、力を PyTorch の決定論的モードの外にある独自の CUDA のコードで計算します。繰り返しの計算を一致させたいときは、UMA、ORB、MACE のいずれかで `--deterministic` を付け、同じ環境で 2 回実行して比べてください。
- `--deterministic` は PyTorch の決定論的アルゴリズム（`torch.use_deterministic_algorithms`）を有効にし、GPU で決定論的に動く版の無い PyTorch の演算 1 つを置き換えます。
- `--deterministic` はプロセス全体に効きます。`all` に付ければ `all` が実行する MLIP の段すべてに効くので、段ごとに付ける必要はありません。
- `--deterministic` を付けると遅くなることがあります。決定論的な GPU の演算は別の遅い実装を使うことがあるので、繰り返しの計算を一致させる必要があるときだけ使ってください。
- `--deterministic` では、実行する演算に PyTorch の決定論的な版が無いときは、再現しない結果を出さずに、エラーで止まります。
- 環境変数 `MLMM_STRICT_DETERMINISTIC=1` でも、CI のジョブや Python API で同じモードになります。この変数があると、`--no-deterministic` を付けてもモードは切れません。
- UMA で `--uma-workers` を 2 以上にすると、`--hessian-calc-mode Analytical` とは併用できず、エラーで止まります。並列の予測器は autograd のモデルを持たないためです。解析 Hessian には `--uma-workers 1` を、複数のワーカーには `FiniteDifference` を使ってください。
- MACE-POLAR以外のMLIPでは、`--embedcharge` はエネルギー、力、Hessian を求めるたびに、MM の点電荷あり・なしで xTB を実行します。ML 領域は 200〜300 原子程度までにし、実際の系で先に計算時間を測ってください。xTB の補正の Hessian は、デフォルトでは ML 原子とリンク水素だけを変位させるので、MM 原子の数が増えても xTB の実行回数は増えません。`--embedcharge-hessian full` では増えます。
- GeForce の GPU（RTX 3090・4080・5080 など）は倍精度の計算が単精度よりはるかに遅いため、`--precision fp64`・`--precision-post fp64` と、ORB・MACE の既定の fp64 では、差分 Hessian が数十倍遅くなります。これらの GPU では UMA の既定（fp32）を使うか、fp64 の計算は A100・H100・GH200・GB200 などのデータセンター向けの GPU で流してください。

## 関連ドキュメント

- [ML/MM 計算機](mlmm-calc.md)：ONIOM の結合、MM の Hessian、Python API（`MLMMCore`、`MLMMASECalculator`、`mlmm`）
- [アーキテクチャ](architecture.md)：ディレクトリの構成と依存の向き
- [デバイス設定 & HPC セットアップ](device-hpc.md)：GPU と CPU の割り当てとジョブのテンプレート
- [MLIP での TS 構造を DFT で検証する](dft-backend.md)：DFT の設定、メモリ、チェックポイント
- [トラブルシューティング](troubleshooting.md)：計算が失敗したとき
