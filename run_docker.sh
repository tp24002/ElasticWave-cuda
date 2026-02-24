#!/bin/bash

# ホスト名取得
HOST=$(hostname)

# ホストキーとマウント元パスの設定
case "$HOST" in
  "kimura-lab-90" | "kimlab-90_gpu0" | "kimlab-90_gpu1")
    HOST_KEY="kimlab-90"
    if [[ "$HOST" == *"_gpu1" ]]; then
      MOUNT_SRC="/home/tp24002/ElasticWave-cuda"
      GPU_ID=1
    else
      MOUNT_SRC="/home/tp24002/ElasticWave-cuda"
      GPU_ID=0
    fi
    ;;

  "kimlab-22" | "kimlab-22_gpu0")
    HOST_KEY="kimlab-22"
    MOUNT_SRC="/home/tp24002/ElasticWave-cuda"
    GPU_ID=0
    ;;

  "KimuLab-2024-18" | "kimlab-18_gpu0")
    HOST_KEY="kimlab-18"
    MOUNT_SRC="/c/Users/tp24002/docker_SRC/ElasticWave-cuda"
    GPU_ID=0
    ;;

  *)
    echo "❌ このホスト名はサポートされていません：$HOST"
    exit 1
    ;;
esac

# 該当ホストのサービス定義を抽出
yq eval ".\"$HOST_KEY\"" overrides/docker.yml > /tmp/override.yml

# Dockerコンテナ起動
docker compose -f docker-compose.yml -f /tmp/override.yml up -d --build

# スクリプトの実行権限付与
chmod +x "$MOUNT_SRC/run_fdtd.sh"
chmod +x "$MOUNT_SRC/binary_search.sh"

echo "✅ chmod +x 完了: $MOUNT_SRC"
