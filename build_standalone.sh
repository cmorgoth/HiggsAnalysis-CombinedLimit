#!/bin/bash

# Build HiggsAnalysis-CombinedLimit standalone with Homebrew dependencies

export BOOST_PREFIX=$(brew --prefix boost)
export EIGEN_PREFIX=$(brew --prefix eigen)
export ROOT_PREFIX=$(root-config --prefix)

echo "Building Combine with:"
echo "  ROOT: $ROOT_PREFIX"
echo "  Boost: $BOOST_PREFIX"
echo "  Eigen: $EIGEN_PREFIX"

# Create a conda-like environment variable so the Makefile uses the right includes
export CONDA_PREFIX=$BOOST_PREFIX

# Build
make CONDA=1 clean || true
make CONDA=1 -j8

echo ""
echo "Build complete!"
echo ""
echo "To use Combine, add to your environment:"
echo "  export PATH=$PWD/build/bin:\$PATH"
echo "  export LD_LIBRARY_PATH=$PWD/build/lib:\$LD_LIBRARY_PATH"
echo "  export PYTHONPATH=$PWD/build/lib/python:\$PYTHONPATH"
