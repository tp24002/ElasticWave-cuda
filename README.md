# ElasticWave-cuda

CUDA で 3次元弾性波動方程式を FDTD で計算する実験用コードです。`fdtd` バイナリをビルドして、YAML 設定に従ってセンサー波形を CSV 出力します。

## 主な機能

- 3D 弾性波の時間発展（CUDA）
- PML 吸収境界（`pml_thickness`）
- 粘性（`Viscous`）による減衰（Q のインデックス指定）
- センサー点の `velocity` / `stress` / `acceleration` を CSV 出力（複数指定可）
- エネルギー履歴から安定性判定（不安定時は終了コード `255` 相当）

## ディレクトリ構成（抜粋）

- `main.cu`: エントリポイント（引数パース）
- `src/fdtd_run.cu`: 実行本体（初期化・時間発展・安定性判定）
- `src/output_csv.cu`, `header/output_csv.h`: センサー出力（CSV）
- `src/`: 初期化・更新・設定読込など
- `header/`: 構造体・カーネル宣言
- `config/base_config.yml`: 基本設定
- `overrides/config.yml`: ホスト名ごとの設定上書き（`yq` でマージ）
- `Dockerfile`, `docker-compose.yml`: CUDA 環境（推奨）
- `run_fdtd.sh`, `binary_search.sh`: ビルド〜実行補助

## 依存関係

推奨: Docker + NVIDIA Container Toolkit（`Dockerfile` は `nvidia/cuda:11.8.0-devel-ubuntu20.04` ベース）

ホストで直接ビルドする場合（Ubuntu 想定）:

- CUDA Toolkit（`nvcc`）
- `make`, `g++`
- `libpng-dev`, `libyaml-cpp-dev`

## ビルド

```bash
make
```

生成物: `./fdtd`

## 実行

```bash
./fdtd <config.yml> [dt_magnification] [Q_index]
```

- `dt_magnification`（省略時 `1`）: 安定条件から計算した `dt` に掛ける係数
- `Q_index`（省略時 `1`）: コンクリート媒質の Q を選ぶインデックス（`1..8`）
  - `Q = {1, 3, 5, 10, 25, 50, 75, 100}`
- 終了コード:
  - `0`: 安定（成功）
  - `255` 相当: 不安定判定（`main()` が `-1` を返すため）

注意:

- 出力先はデフォルトで `"/home/user/data"` です（Docker での実行を前提）。

## Docker での実行（推奨）

`run_docker.sh` は実験環境（ホスト名）に依存した override を自動適用して `docker compose up -d --build` します。

```bash
./run_docker.sh
```

起動後、コンテナ内で実行します（例）:

```bash
./run_fdtd.sh
# または
./binary_search.sh
```

`run_fdtd.sh` / `binary_search.sh` はコンテナのホスト名末尾（`*_gpu0`, `*_gpu1`）から GPU ID を推定し、`/home/user/gpu<id>` を作業ディレクトリとして使います。

### 自分の環境で動かす場合

`run_docker.sh` が想定していないホスト名の場合は、以下のどちらかで調整してください。

1) `overrides/docker.yml` に自分用のブロックを追加し、`yq` で切り出して起動:

```bash
yq eval '."<host_key>"' overrides/docker.yml > /tmp/override.yml
docker compose -f docker-compose.yml -f /tmp/override.yml up -d --build
```

2) `docker-compose.yml` に直接 `volumes:` / `hostname:` を書く

どちらの方法でも、コンテナ内で以下のパスになるようにマウントしてください。

- このリポジトリ: `/home/user/gpu0`（または `/home/user/gpu1`）
- 出力先: `/home/user/data`

## 設定ファイル（YAML）

基本は `config/base_config.yml` を編集します（`overrides/config.yml` でホスト名ごとに上書き可能）。

主なキー:

- `domain.region.{x,y,z}`: 計算領域サイズ（セル数）
- `domain.air_st`, `domain.air_size`: air 領域の開始位置とサイズ（**1-based**）
- `domain.con_st`, `domain.con_size`: concrete 領域の開始位置とサイズ（**1-based**）
- `cell_mode`:
  - `true`: `cell_size = (minV / ip.freq) / cell_magnification` で自動決定
  - `false`: `cell_size` をそのまま使用
- `pml_thickness`: PML 厚み（`0` で無効）
- `sensors`: センサー座標の配列（`[x, y, z]`、**1-based**）
- `ip`（入力波）:
  - `point`（**1-based**）
  - `mode`: `100(sin)`, `101(cos)`, `102(ricker)`
  - `kind`: `1000(T)`, `1001(V)`
  - `freq`, `amplitude`
- `ratio`: 出力先ディレクトリ名に使用（`/home/user/data/ratio<ratio>/`）
- `Viscous`: `true/false`
- `output.kinds`: 出力する種類（複数指定可）
  - `velocity`, `stress`, `acceleration`（`accel` も可）
  - 未指定時は `velocity`

## 出力

（コンテナ内パス）`/home/user/data` 配下に出力します。

- `/home/user/data/ratio<ratio>/test<N>.csv`: センサー波形（`step` + 各センサーの列）
- `/home/user/data/ratio<ratio>/domain_config.json`: 実行時設定のダンプ
- `/home/user/data/stability.json`: 安定性判定ログ（JSON Lines 形式で追記）

## 環境変数（任意）

- `WEBHOOK_URL`: `run_fdtd.sh` / `binary_search.sh` が Slack に結果通知します（未設定なら通知しません）

## トラブルシューティング

- `Unknown output kind in config`: `output.kinds` に `velocity|stress|acceleration`（または `accel`）以外が入っています
- `Index out of bounds`: `sensors` / `ip.point` が `domain.region` の範囲外です（設定は 1-based）
- 出力先エラー: `/home/user/data` に書き込めるように volume マウント／権限を確認してください
