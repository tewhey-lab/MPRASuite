# Containers

| file | for |
| --- | --- |
| `Dockerfile` | Docker image, `-profile docker` |
| `mprasuite.def` | the same image built by Apptainer without Docker, `-profile apptainer` |
| `environment.yml` | Conda environment, `-profile conda` |

Both images are built in two stages, so that the compilers stay out of the final one. It contains Python, MPRASuite and its
Python dependencies. There is no R, Perl, Java or Cromwell, and none of FLASH2, minimap2 or samtools: that code is part of
MPRASuite now. preseq, which only `--preseq` needs, runs in its own image from BioContainers.

No image is published at `ghcr.io/tewhey-lab/mprasuite` yet. Until then, build it from a clean clone, without the gigabytes that
the compiler leaves in `rust/target`, and name it on the command line:

    apptainer build mprasuite.sif containers/mprasuite.def
    nextflow run main.nf -profile apptainer -with-apptainer $PWD/mprasuite.sif ...

    docker build -f containers/Dockerfile -t mprasuite:local .
    nextflow run main.nf -profile docker -with-docker mprasuite:local ...

The Apptainer recipe takes about a minute, needs no root privileges and gives an image of 170 MB. With the test profile of the
workflow, all result tables were the same byte for byte in it as outside. **The Dockerfile has the same steps but has not been used
yet.**

When the version changes, change it in `pyproject.toml`, `python/mprasuite/__init__.py`, `containers/environment.yml` and
twice in `nextflow.config` (`manifest.version` and `process.container`); `pytest tests/nextflow` checks that they agree.
