FROM gcc:13.2.0

ARG CFLAGS=-Og

RUN apt-get update --yes --force-yes \
    && apt-get install --yes --force-yes cmake

RUN git clone -b stable https://github.com/likle/cargs.git \
    && mkdir cargs/build \
    && cd cargs/build \
    && cmake -DCMAKE_BUILD_TYPE=Debug .. \
    && make \
    && make install

RUN wget https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz \
    && tar -xf gmp-6.3.0.tar.xz && cd gmp-6.3.0 \
    && ./configure \
    && make \
    && make check

RUN wget https://www.mpfr.org/mpfr-current/mpfr-4.2.1.tar.xz \
    && tar -xf mpfr-4.2.1.tar.xz \
    && cd mpfr-4.2.1 \
    && ./configure --with-gmp-lib=/gmp-6.3.0/.libs --with-gmp-include=/gmp-6.3.0 \
    && make \
    && make check


RUN git clone -b v3.1.3 https://github.com/flintlib/flint.git \
    && cd flint \
    && ./bootstrap.sh \
    && ./configure --with-gmp-lib=/gmp-6.3.0/.libs --with-gmp-include=/gmp-6.3.0 --with-mpfr-lib=/mpfr-4.2.1/src/.libs --with-mpfr-include=/mpfr-4.2.1/src \
    && make \
    && make check

COPY . /usr/src/myapp
WORKDIR /usr/src/myapp
RUN gcc -o myapp main.c
CMD ["./myapp"]