FROM rust:1.93.1-slim-bookworm AS builder
WORKDIR /src
COPY Cargo.toml Cargo.lock README.md ./
COPY src/ src/
COPY examples/ examples/
COPY benches/ benches/

# Both disciplines share the same dependencies and release build.
ARG BORA=true
ENV CARGO_PROFILE_RELEASE_STRIP=symbols
RUN --mount=type=cache,target=/usr/local/cargo/registry \
    --mount=type=cache,target=/src/target \
    set -eu; \
    features=vtk,philote,parallel; \
    case "$BORA" in \
        true) features="$features,bora" ;; \
        false) ;; \
        *) echo "BORA must be true or false" >&2; exit 1 ;; \
    esac; \
    cargo build --locked --release --no-default-features --features "$features" \
        --example philote_vlm_server --example philote_mesh_server \
    && mkdir /out \
    && cp target/release/examples/philote_*_server /out/

FROM debian:bookworm-slim AS runtime
COPY LICENSE /usr/share/doc/zephyr/LICENSE
USER nobody

FROM runtime AS mesh-server
COPY --from=builder /out/philote_mesh_server /usr/local/bin/
EXPOSE 50052
ENTRYPOINT ["/usr/local/bin/philote_mesh_server"]
CMD ["0.0.0.0:50052"]

# The default image serves the VLM discipline.
FROM runtime AS vlm-server
COPY --from=builder /out/philote_vlm_server /usr/local/bin/
EXPOSE 50051
ENTRYPOINT ["/usr/local/bin/philote_vlm_server"]
CMD ["0.0.0.0:50051"]
