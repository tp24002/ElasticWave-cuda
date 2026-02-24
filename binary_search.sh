#!/bin/bash

# ホスト名取得
HOSTNAME=$(hostname)  # 例: kimlab-90_gpu1
# GPU番号を抽出
GPU_ID=$(echo "$HOSTNAME" | sed -n 's/.*_gpu\([0-9]\+\)$/\1/p')

WORKDIR="/home/user/gpu${GPU_ID}"

# 作業ディレクトリに移動
cd "$WORKDIR" || { echo "❌ 作業ディレクトリが見つかりません: $WORKDIR"; exit 1; }

make clean

# make 実行
echo "🔨 Building with make..."
make || { echo "❌ Build failed"; exit 1; }
echo "✅ Done!"

WEBHOOK_URL="$WEBHOOK_URL"  # 環境変数から取得
FAILED=0
START=$(date +%s.%N)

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
# 二分探索用（最大試行回数）
NUM_RUNS_i=200  # 安全マージンを考慮して増加
# 品質因子変更用
NUM_RUNS_j=8
# 成功回数（式33に対応）
NUM_SUCCESS=1
# 収束判定用の閾値（式32に対応: βU - βL ≤ 10^-3）
CONVERGENCE_THRESHOLD=0.001

for j in $(seq 1 $NUM_RUNS_j); do
    DT_MIN=0.8
    DT_MAX=1.1
    SUCCESS_COUNT=0
    LAST_RETURN_CODE=-1  # 最後の試行の戻り値を保持
    
    echo "=== Q-factor index $j 開始 ==="
    
    for i in $(seq 1 $NUM_RUNS_i); do
        echo "Run #$i (Q_index=$j)"
        echo "$i/$NUM_RUNS_i (Q=$j)" > "progress.txt"
        
        DT_AVE=$(echo "scale=6; ($DT_MIN + $DT_MAX) / 2" | bc)
        ./fdtd "$OUTFILE" "$DT_AVE" "$j"
        LAST_RETURN_CODE=$?

        if [ $LAST_RETURN_CODE -eq 0 ]; then
            # 安定 → 下限を更新
            DT_MIN=$DT_AVE
            SUCCESS_COUNT=$((SUCCESS_COUNT + 1))
        elif [ $LAST_RETURN_CODE -eq 255 ]; then
            # 不安定 → 上限を更新、成功カウントをリセット
            DT_MAX=$DT_AVE
            SUCCESS_COUNT=0
        else
            echo "❌ Run #$i failed with code $LAST_RETURN_CODE."
            FAILED=1
            break
        fi

        # 区間幅を計算（論文の式32）
        INTERVAL_WIDTH=$(echo "scale=6; $DT_MAX - $DT_MIN" | bc)
        INTERVAL_CONVERGED=$(echo "$INTERVAL_WIDTH <= $CONVERGENCE_THRESHOLD" | bc)
        
        # 論文の収束条件（式32 AND 式33）+ ユーザー要求（最終試行が安定）
        if [ $INTERVAL_CONVERGED -eq 1 ] && [ $SUCCESS_COUNT -ge $NUM_SUCCESS ] && [ $LAST_RETURN_CODE -eq 0 ]; then
            echo "✅ 全収束条件を満たしました"
            echo "   📏 区間幅: $INTERVAL_WIDTH ≤ $CONVERGENCE_THRESHOLD (式32)"
            echo "   📊 連続成功: $SUCCESS_COUNT ≥ $NUM_SUCCESS 回 (式33)"
            echo "   🎯 最終判定: 安定 (RETURN_CODE=0)"
            echo "   🔢 最終 β値: $DT_AVE"
            break
        fi
        
        # 進捗表示
        if [ $INTERVAL_CONVERGED -eq 1 ]; then
            echo "📊 区間幅収束済み ($INTERVAL_WIDTH), 連続成功: $SUCCESS_COUNT/$NUM_SUCCESS, 最終: $LAST_RETURN_CODE"
        else
            echo "📊 区間幅: $INTERVAL_WIDTH, 連続成功: $SUCCESS_COUNT/$NUM_SUCCESS, 最終: $LAST_RETURN_CODE"
        fi
        
        # 基本試行回数の半分を超えた場合の警告
        if [ $i -eq $((NUM_RUNS_i / 2)) ]; then
            echo "⚠️  試行回数が${i}回に達しました。継続中..."
        fi
    done
    
    # 最大試行回数に達しても収束しなかった場合
    if [ $i -ge $NUM_RUNS_i ]; then
        echo "❌ Q_index=$j: 最大試行回数($NUM_RUNS_i)に達しましたが収束しませんでした"
        echo "   最終区間幅: $INTERVAL_WIDTH"
        echo "   最終連続成功: $SUCCESS_COUNT"
        echo "   最終判定: $LAST_RETURN_CODE"
        FAILED=1
    fi
    
    echo "=== Q-factor index $j 完了 ==="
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
        MESSAGE="❌ ${HOSTNAME}の処理が失敗しました（実行時間: ${ELAPSED_SEC_FMT} 秒 / ${ELAPSED_MIN_FMT} 分 / ${ELAPSED_HOUR_FMT} 時）"
    else
        MESSAGE="✅ ${HOSTNAME}の処理が完了しました（実行時間: ${ELAPSED_SEC_FMT} 秒 / ${ELAPSED_MIN_FMT} 分 / ${ELAPSED_HOUR_FMT} 時）"
    fi
    curl -X POST -H 'Content-type: application/json' --data "{\"text\":\"${MESSAGE}\"}" "$WEBHOOK_URL"
fi

# 進捗ファイル削除
rm -f "progress.txt"
