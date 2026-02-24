# オブジェクト出力ディレクトリを自動で作成
$(shell mkdir -p object)

# 出力ファイル
TARGET = fdtd
OBJECTS = ./object/main.o ./object/fdtd_run.o ./object/output_csv.o ./object/init.o ./object/update.o ./object/insert.o ./object/load.o ./object/debug.o

# コンパイル・リンクオプション
NVCCFLAGS = -std=c++17 -rdc=true -O3 -Xcompiler -fopenmp -lineinfo
LDFLAGS = -lpng -lyaml-cpp

# 実行ファイル作成
$(TARGET): $(OBJECTS)
	nvcc $(NVCCFLAGS) -o $(TARGET) $(OBJECTS) $(LDFLAGS)

# 各オブジェクトファイルのビルドルール
./object/main.o: ./main.cu
	nvcc $(NVCCFLAGS) -o ./object/main.o -c ./main.cu

./object/fdtd_run.o: ./src/fdtd_run.cu
	nvcc $(NVCCFLAGS) -o ./object/fdtd_run.o -c ./src/fdtd_run.cu

./object/output_csv.o: ./src/output_csv.cu
	nvcc $(NVCCFLAGS) -o ./object/output_csv.o -c ./src/output_csv.cu

./object/init.o: ./src/init.cu
	nvcc $(NVCCFLAGS) -o ./object/init.o -c ./src/init.cu

./object/update.o: ./src/update.cu
	nvcc $(NVCCFLAGS) -o ./object/update.o -c ./src/update.cu

./object/insert.o: ./src/insert.cu
	nvcc $(NVCCFLAGS) -o ./object/insert.o -c ./src/insert.cu

./object/load.o: ./src/load.cu
	nvcc $(NVCCFLAGS) -o ./object/load.o -c ./src/load.cu

./object/debug.o: ./debug/debug.cu ./debug/debug.h
	nvcc $(NVCCFLAGS) -o ./object/debug.o -c ./debug/debug.cu

# クリーン
clean:
	rm -f ./object/*.o $(TARGET)
