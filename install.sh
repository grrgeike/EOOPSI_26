# #!/bin/bash
# set -e

# echo "=============================="
# echo "  EOOPSI / libscapi 环境自动安装脚本"
# echo "=============================="

# sudo apt update

# echo ">>> 安装必备工具: build-essential、curl、wget、git"
# sudo apt install -y build-essential wget curl git pkg-config

# echo ">>> 安装 GMP（NTL 依赖）"
# sudo apt install -y libgmp-dev libgmpxx4ldbl

# echo ">>> 安装 Boost（用于 random.hpp 等）"
# sudo apt install -y libboost-all-dev

# echo ">>> 安装 OpenSSL"
# sudo apt install -y libssl-dev

# echo ">>> 安装 xxHash"
# sudo apt install -y xxhash libxxhash-dev

# echo ">>> 安装最新 CMake（官方预编译版）"
# CMAKE_VERSION=$(wget -qO- https://api.github.com/repos/Kitware/CMake/releases/latest | grep tag_name | cut -d '"' -f 4)
# wget https://github.com/Kitware/CMake/releases/download/${CMAKE_VERSION}/cmake-${CMAKE_VERSION}-linux-x86_64.sh -O cmake_latest.sh
# sudo sh cmake_latest.sh --skip-license --prefix=/usr/local
# rm cmake_latest.sh
# cmake --version

# echo ">>> 安装 NTL（自动编译）"
# NTL_VERSION=11.5.1
# wget https://libntl.org/ntl-${NTL_VERSION}.tar.gz
# tar -xzf ntl-${NTL_VERSION}.tar.gz
# cd ntl-${NTL_VERSION}/src

# ./configure NTL_THREADS=on NTL_GMP_LIP=on
# make -j$(nproc)
# sudo make install

# cd ../..
# rm -rf ntl-${NTL_VERSION}*

# echo "=============================="
# echo "  所有依赖项安装完成！"
# echo "  现在你可以运行："
# echo "  rm -rf build && mkdir build && cd build && cmake .. && make -j"
# echo "=============================="

#!/bin/bash
set -e

echo "========================================"
echo "     EOOPSI / SCAPI / NTL 安装脚本"
echo "========================================"

sudo apt update

echo ">>> 安装基础工具与依赖 (build-essential, GMP, OpenSSL, Boost, xxHash)"
sudo apt install -y build-essential wget curl git pkg-config
sudo apt install -y libgmp-dev libgmpxx4ldbl
sudo apt install -y libssl-dev
sudo apt install -y libboost-all-dev
sudo apt install -y xxhash libxxhash-dev

echo ">>> 安装最新 CMake（官方预编译版）"
RAW_TAG=$(wget -qO- https://api.github.com/repos/Kitware/CMake/releases/latest | grep tag_name | cut -d '"' -f 4)
CMAKE_VERSION=$(echo $RAW_TAG | sed 's/^v//')

wget https://github.com/Kitware/CMake/releases/download/${RAW_TAG}/cmake-${CMAKE_VERSION}-linux-x86_64.sh -O cmake_latest.sh
sudo sh cmake_latest.sh --skip-license --prefix=/usr/local
rm cmake_latest.sh
cmake --version

echo ">>> 下载并安装 NTL (含 mat_GF2E.h)"
NTL_VERSION=11.5.1
wget https://libntl.org/ntl-${NTL_VERSION}.tar.gz
tar -xzf ntl-${NTL_VERSION}.tar.gz
cd ntl-${NTL_VERSION}/src

./configure NTL_THREADS=on NTL_GMP_LIP=on DEF_PREFIX=/usr/local
make -j$(nproc)
sudo make install

cd ../..
rm -rf ntl-${NTL_VERSION}*

echo ">>> 检查 NTL 文件是否正确安装..."
if [ -f /usr/local/include/NTL/mat_GF2E.h ]; then
    echo ">>> ✔ NTL 安装成功：mat_GF2E.h 找到!"
else
    echo ">>> ✘ 错误：NTL 安装失败，未找到 mat_GF2E.h"
    echo "    你可能使用了旧版本 NTL，请重新运行本脚本"
    exit 1
fi

if [ -f /usr/local/include/NTL/GF2E.h ]; then
    echo ">>> ✔ GF2E.h 找到!"
else
    echo ">>> ✘ 错误：未找到 GF2E.h"
    exit 1
fi

echo "========================================"
echo " 所有依赖安装完成！"
echo " 现在你可以执行："
echo " rm -rf build && mkdir build && cd build && cmake .. && make -j"
echo "========================================"
