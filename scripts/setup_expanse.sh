#!/bin/bash
# One-time setup: installs plantri, Regina and this project under $HOME/knots.
# Run on a login node from the repo folder: bash scripts/setup_expanse.sh
set -e

PREFIX=$HOME/knots
REPO=$(pwd)
JOBS=${JOBS:-8}
mkdir -p $PREFIX/src $PREFIX/bin

source $REPO/scripts/env.sh

# Libraries Regina needs, without root access.
if [ ! -x $PREFIX/bin/micromamba ]; then
    cd $PREFIX
    curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
fi
if [ ! -f $PREFIX/env/lib/libgmp.so ]; then
    rm -rf $PREFIX/env
    $PREFIX/bin/micromamba create -y -p $PREFIX/env -c conda-forge gmp libxml2 libxml2-devel zlib lmdb
fi

# plantri
if [ ! -x $PREFIX/bin/plantri ]; then
    cd $PREFIX/src
    curl -sLO https://users.cecs.anu.edu.au/~bdm/plantri/plantri55.tar.gz
    tar xzf plantri55.tar.gz
    cd plantri55
    make plantri
    cp plantri $PREFIX/bin/
fi

# Burton's published tables, for checking our results
if [ ! -f $PREFIX/published/16n-hyp.csv ]; then
    mkdir -p $PREFIX/published
    cd $PREFIX/published
    curl -sLO https://www.maths.uq.edu.au/~bab/knots/all_3-12.tar.bz2
    curl -sLO https://www.maths.uq.edu.au/~bab/knots/all_13-16.tar.bz2
    tar xjf all_3-12.tar.bz2
    tar xjf all_13-16.tar.bz2
    cp 3-12/*.csv 13-16/*.csv .
fi

# The libraries above use a newer C++ runtime than the gcc module, so link everything to it.
LINK="-L$PREFIX/env/lib -Wl,--enable-new-dtags -Wl,-rpath,$PREFIX/env/lib -Wl,-rpath,$PREFIX/regina/lib64 -Wl,-rpath,$PREFIX/regina/lib"

# Regina engine only
if [ ! -x $PREFIX/regina/bin/regina-engine-config ]; then
    cd $PREFIX/src
    curl -sLO https://github.com/regina-normal/regina/releases/download/regina-7.4.1/regina-7.4.1.tar.gz
    tar xzf regina-7.4.1.tar.gz
    rm -rf regina-7.4.1/build
    mkdir -p regina-7.4.1/build
    cd regina-7.4.1/build
    cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$PREFIX/regina \
        -DCMAKE_PREFIX_PATH=$PREFIX/env -DDISABLE_GUI=1 -DDISABLE_PYTHON=1 -DDISABLE_UTILS=1 \
        -DCMAKE_EXE_LINKER_FLAGS="$LINK" -DCMAKE_SHARED_LINKER_FLAGS="$LINK"
    make -j$JOBS
    make install
fi

# This project
cd $REPO
rm -rf build
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXE_LINKER_FLAGS="$LINK"
make -j$JOBS
if [ ! -x census ] || [ ! -x compare ]; then
    echo "census or compare was not built: check that cmake found MPI and OpenMP above"
    exit 1
fi
echo "Done. census is at $REPO/build/census"
