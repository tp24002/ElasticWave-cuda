#!/bin/bash

# ホスト名取得
HOSTNAME=$(hostname)  # 例: kimlab-90_gpu1
# GPU番号を抽出
GPU_ID=$(echo "$HOSTNAME" | sed -n 's/.*_gpu\([0-9]\+\)$/\1/p')

WORKDIR="/home/user/gpu${GPU_ID}"

# 作業ディレクトリに移動
cd "$WORKDIR" || { echo "❌ 作業ディレクトリが見つかりません: $WORKDIR"; exit 1; }

# make 実行
echo "🔨 Building with make..."
make || { echo "❌ Build failed"; exit 1; }
echo "✅ Done!"

# i:内側ループ
NUM_RUNS_i=1
# j:外側ループ
NUM_RUNS_j=1
WEBHOOK_URL="$WEBHOOK_URL"
FAILED=0
START=$(date +%s.%N)

RETURN_CODE=0

# セクション名
SECTION_NAME="$HOSTNAME"  # 例: kimlab-90_gpu1

# 出力ファイル名
OUTFILE="config/config_gpu${GPU_ID}.yml"

# base_config.ymlをコメント・空行除去してコピー
grep -v '^\s*#' config/base_config.yml | grep -v '^$' > "$OUTFILE"

# overrides/config.yml から該当セクションだけ抽出して base_config.yml に上書き
yq eval ".\"$SECTION_NAME\"" overrides/config.yml | \
  yq eval-all 'select(filename == "'"$OUTFILE"'") * select(filename == "-")' "$OUTFILE" - > "${OUTFILE}.tmp" && \
  mv "${OUTFILE}.tmp" "$OUTFILE"

# 実行ループ
for j in $(seq 1 $NUM_RUNS_j); do
    echo "Run #$j / $NUM_RUNS_j"
    for i in $(seq 1 $NUM_RUNS_i); do
        echo "Run #$i / $NUM_RUNS_i"
        echo "$i/$NUM_RUNS_i   $j/$NUM_RUNS_j" > "progress.txt"
        
        ./fdtd "$OUTFILE" $((i)) $((j))
        RETURN_CODE=$?

        if [ $RETURN_CODE -eq 0 ]; then
            echo "✅ Run #$i succeeded. Exiting early as return code is 0."
            break
        else
            echo "❌ Run #$i failed with code $RETURN_CODE."
            FAILED=1
            continue
        fi
    done
done

# 実行時間の計算
END=$(date +%s.%N)
ELAPSED_SEC=$(echo "$END - $START" | bc -l)
ELAPSED_MIN=$(echo "$ELAPSED_SEC / 60" | bc -l)
ELAPSED_HOUR=$(echo "$ELAPSED_MIN / 60" | bc -l)

ELAPSED_SEC_FMT=$(printf "%.2f" "$ELAPSED_SEC")
ELAPSED_MIN_FMT=$(printf "%.2f" "$ELAPSED_MIN")
ELAPSED_HOUR_FMT=$(printf "%.2f" "$ELAPSED_HOUR")

# Slack通知
if command -v curl >/dev/null 2>&1; then
    if [ "$FAILED" -eq 1 ]; then
        MESSAGE="❌ の処理が途中で失敗しました（${i}, ${j}回目で停止 実行時間: ${ELAPSED_SEC_FMT} 秒 / ${ELAPSED_MIN_FMT} 分 / ${ELAPSED_HOUR_FMT} 時）"
    else
        MESSAGE="✅ の処理が完了しました（${NUM_RUNS_i}, ${NUM_RUNS_j}回実行, 実行時間: ${ELAPSED_SEC_FMT} 秒 / ${ELAPSED_MIN_FMT} 分 / ${ELAPSED_HOUR_FMT} 時）"
    fi
    curl -X POST -H 'Content-type: application/json' --data "{\"text\":\"${MESSAGE}\"}" "$WEBHOOK_URL"
fi

# 進捗ファイル削除
rm -f "progress.txt"