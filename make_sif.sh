mkdir -p /var/tmp/$USER/singularity
export SINGULARITY_TMPDIR=/var/tmp/$USER/singularity
export SINGULARITY_CACHEDIR=/var/tmp/$USER/singularity

singularity build --fakeroot envs/md_env.sif envs/Singularity.def
