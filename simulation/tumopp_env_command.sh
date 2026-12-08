module use /usr/local/package/modulefiles
module load R/4.6.0
#echo "done load module"

eval "$(~/miniconda3/bin/conda shell.bash hook)"
conda activate tumopp-build
#echo "done activate conda env"

export PATH=$HOME/IoD/tumopp_local/bin:$PATH
export CMAKE_PREFIX_PATH=$CONDA_PREFIX:$CMAKE_PREFIX_PATH
export PKG_CONFIG_PATH=$CONDA_PREFIX/lib/pkgconfig:$PKG_CONFIG_PATH
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
#which tumopp

