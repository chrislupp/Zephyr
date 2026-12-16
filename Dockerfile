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
    case "$BORA" in \
        true) set -- --features philote,parallel ;; \
        false) set -- --no-default-features --features vtk,philote,parallel ;; \
        *) echo "BORA must be true or false" >&2; exit 1 ;; \
    esac; \
    cargo build --locked --release "$@" \
        --example philote_vlm_server --example philote_mesh_server; \
    mkdir -p /out/bora; \
    cp target/release/examples/philote_*_server /out/; \
    if [ "$BORA" = true ]; then \
        version=$(awk -F '"' '$2 == "bora-foil" { getline; print $2; exit }' Cargo.lock); \
        set -- "$CARGO_HOME"/registry/src/*/bora-foil-"$version"; \
        test "$#" -eq 1; \
        cp -r "$1/data" "$1/LICENSE" "$1/NOTICE" /out/bora/; \
    fi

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
# Bora normally reads its weights from Cargo's source tree in the builder.
COPY --from=builder /out/bora/ /usr/local/share/bora/
ENV BORA_DATA_DIR=/usr/local/share/bora/data
COPY --from=builder /out/philote_vlm_server /usr/local/bin/
EXPOSE 50051
ENTRYPOINT ["/usr/local/bin/philote_vlm_server"]
CMD ["0.0.0.0:50051"]
