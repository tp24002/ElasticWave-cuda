FROM nvidia/cuda:11.8.0-devel-ubuntu20.04

ENV DEBIAN_FRONTEND=noninteractive

# 必要パッケージのインストール（yqはwgetでインストール）
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        libpng-dev \
        build-essential \
        libyaml-cpp-dev \
        wget \
        gnupg2 \
        tzdata \
        curl \
        bc \
        make \
        git \
        nlohmann-json3-dev \
        ca-certificates && \
    # Go製yqを手動でインストール（aptのyqは非対応）
    wget https://github.com/mikefarah/yq/releases/latest/download/yq_linux_amd64 -O /usr/bin/yq && \
    chmod +x /usr/bin/yq && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

# Nsight Systems & Compute のキーとリポジトリを追加・インストール
RUN wget https://developer.download.nvidia.com/devtools/repos/ubuntu2004/amd64/nvidia.pub && \
    gpg --dearmor < nvidia.pub > /usr/share/keyrings/nvidia-archive-keyring.gpg && \
    echo "deb [signed-by=/usr/share/keyrings/nvidia-archive-keyring.gpg] https://developer.download.nvidia.com/devtools/repos/ubuntu2004/amd64 /" > /etc/apt/sources.list.d/nvidia-nsight.list && \
    apt-get update && \
    apt-get install -y nsight-systems nsight-compute && \
    rm -f nvidia.pub && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /home/user