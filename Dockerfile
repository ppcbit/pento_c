FROM gcc:latest

ARG CFLAGS=-Og

RUN apt-get update --yes --force-yes \
    && apt-get install --yes --force-yes cmake

RUN apt-get update --yes --force-yes \
    && apt-get install --yes --force-yes gdb
RUN echo "set auto-load safe-path /" >> /root/.gdbinit

RUN wget https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz \
    && tar -xf gmp-6.3.0.tar.xz && cd gmp-6.3.0 \
    && ./configure --prefix=/usr/pento_c/ \
    && make \
    && make check \
    && make install

RUN wget https://www.mpfr.org/mpfr-current/mpfr-4.2.1.tar.xz \
    && tar -xf mpfr-4.2.1.tar.xz \
    && cd mpfr-4.2.1 \
    && ./configure --prefix=/usr/pento_c/ --with-gmp-lib=/usr/pento_c/lib --with-gmp-include=/usr/pento_c/include \
    && make \
    && make check \
    && make install

RUN git clone -b v3.1.3 https://github.com/flintlib/flint.git \
    && cd flint \
    && ./bootstrap.sh \
    && ./configure --prefix=/usr/pento_c/ --with-gmp-lib=/usr/pento_c/lib --with-gmp-include=/usr/pento_c/include --with-mpfr-lib=/usr/pento_c/lib --with-mpfr-include=/usr/pento_c/include \
    && make \
    && make check \
    && make install

RUN git clone -b stable https://github.com/likle/cargs.git \
    && mkdir cargs/build \
    && cd cargs/build \
    && cmake .. \
    && make

RUN cp -r /cargs/include/* /usr/pento_c/include/

RUN git clone -b cmocka-1.1.7 https://gitlab.com/cmocka/cmocka.git \
    && mkdir cmocka/build \
    && cd cmocka/build \
    && cmake -DCMAKE_INSTALL_PREFIX=/usr/pento_c/ .. \
    && make \
    && make install

RUN cp -r /cargs/include/* /usr/pento_c/include/

# COPY src/. /usr/pento_c/src/
# RUN cp -r /cargs/src/* /usr/pento_c/src/

# RUN gcc -v -Og -c -shared -I/usr/pento_c/include/ /cargs/src/cargs.c -o /usr/pento_c/lib/libcargs.so
# RUN gcc -v -pg -Og -I/usr/pento_c/include/ -L/usr/pento_c/lib/ -lflint -lcargs /usr/pento_c/src/main.c -o /usr/pento_c/pento_c

ENV LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:/usr/pento_c/lib/"
# CMD ["./pento_c"]