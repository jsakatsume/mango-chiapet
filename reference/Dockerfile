FROM ubuntu:24.04@sha256:b7521181b30c566b297c6b60a0a59124213353c05552c67c76285ffef2866486 AS analysis-tools

SHELL ["/bin/bash", "-e", "-o", "pipefail", "-c"]
ARG DEBIAN_FRONTEND=noninteractive
ENV LC_ALL=C

# The minimal base needs CA certificates before apt can use the HTTPS snapshot.
ADD --checksum=sha256:f9fbacd417b515450b831032cc39d18059e9874e67525679a43c16071dabf9a0 https://snapshot.ubuntu.com/ubuntu/20261125T000000Z/pool/main/c/ca-certificates/ca-certificates_20260816ubuntu0.24.04.2_all.deb /tmp/snapshot-ca.deb
RUN dpkg-deb -x /tmp/snapshot-ca.deb /tmp/snapshot-ca && mkdir -p /etc/ssl/certs && \
    cat /tmp/snapshot-ca/usr/share/ca-certificates/mozilla/*.crt > /etc/ssl/certs/ca-certificates.crt && \
    rm -rf /tmp/snapshot-ca /tmp/snapshot-ca.deb && \
    sed -i 's|^URIs:.*|URIs: https://snapshot.ubuntu.com/ubuntu/20261125T000000Z/|' /etc/apt/sources.list.d/ubuntu.sources && \
    apt-get -o Acquire::Check-Valid-Until=false -o Acquire::Retries=5 --error-on=any update && \
    apt-get install -y --no-install-recommends ca-certificates curl python3 \
        g++-9=9.5.0-6ubuntu2.1 bowtie=1.3.1-3 coreutils=9.4-3ubuntu6.3 gzip=1.12-1ubuntu3.2 && \
    cd /tmp && \
    curl -fsSLO https://cloud.r-project.org/bin/linux/ubuntu/noble-cran40/r-base-core_4.6.2-2.2404.0_amd64.deb && \
    curl -fsSLO https://cloud.r-project.org/bin/linux/ubuntu/noble-cran40/r-base-dev_4.6.2-2.2404.0_all.deb && \
    echo '15e667f50e46132877db178d3bed3cd6e742ff92a0b74e3caea8fcb0661b96c3  r-base-core_4.6.2-2.2404.0_amd64.deb' | sha256sum -c - && \
    echo 'a7b67564267e003a3d731a552ac7b7791f2fa1afb4d2fc0b094b3d050d79b364  r-base-dev_4.6.2-2.2404.0_all.deb' | sha256sum -c - && \
    apt-get install -y --no-install-recommends ./r-base-*.deb && rm ./r-base-*.deb && \
    rm -rf /var/lib/apt/lists/*

COPY conda-linux-64.lock /opt/mango/conda-linux-64.lock
RUN curl -fsSL https://github.com/mamba-org/micromamba-releases/releases/download/2.3.2-0/micromamba-linux-64 -o /tmp/micromamba && \
    echo 'ffc3cb8d52d4d6b354bdbb979c407719c485392b74e462cbd50811aa88e58f85  /tmp/micromamba' | sha256sum -c - && \
    chmod +x /tmp/micromamba && \
    MAMBA_ROOT_PREFIX=/tmp/mamba /tmp/micromamba --no-rc create -y -p /opt/mango-tools -f /opt/mango/conda-linux-64.lock && \
    rm -rf /tmp/mamba /tmp/micromamba

ENV PATH="/opt/mango-tools/bin:${PATH}"
COPY macs2-build-requirements.txt /opt/mango/
RUN python -m pip install --no-cache-dir --no-deps --only-binary=:all: --require-hashes -r /opt/mango/macs2-build-requirements.txt && \
    CC=gcc CXX=g++ LDSHARED='gcc -shared' python -m pip install --no-cache-dir --no-deps --no-build-isolation \
        'https://files.pythonhosted.org/packages/source/M/MACS2/MACS2-2.2.6.tar.gz#sha256=ca9e43f8cf15312ace9afa0a9bf67e8072227376235b7b0f18dd2dcac17dea42'

FROM analysis-tools AS reference
ENV R_LIBS_SITE=/opt/mango/R-library
COPY r-packages.lock Makevars /opt/mango/
RUN mkdir -p "$R_LIBS_SITE" && \
    while read -r package version repo commit; do \
        curl -fsSL "https://codeload.github.com/$repo/tar.gz/$commit" -o "/tmp/$package.tar.gz"; \
        R CMD INSTALL --no-multiarch -l "$R_LIBS_SITE" "/tmp/$package.tar.gz"; \
        Rscript --vanilla -e 'a <- commandArgs(TRUE); stopifnot(packageDescription(a[1])$Version == a[2])' "$package" "$version"; \
        rm "/tmp/$package.tar.gz"; \
    done < /opt/mango/r-packages.lock

ARG MANGO_COMMIT=f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2
RUN mkdir -p /opt/mango/src && \
    curl -fsSL "https://codeload.github.com/nakatolab/mango_multithreads_wang/tar.gz/$MANGO_COMMIT" | tar -xz --strip-components=1 -C /opt/mango/src && \
    R_MAKEVARS_USER=/opt/mango/Makevars R CMD INSTALL --no-multiarch -l "$R_LIBS_SITE" /opt/mango/src

WORKDIR /tmp
CMD ["Rscript", "/opt/mango/src/mango_SRA.R", "--help"]
