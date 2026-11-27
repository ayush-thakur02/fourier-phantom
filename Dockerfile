# syntax=docker/dockerfile:1

FROM gcc:13-bookworm AS build
WORKDIR /src
COPY . .
RUN make

FROM debian:bookworm-slim
RUN useradd --system --uid 10001 --no-create-home fftforge
COPY --from=build /src/bin/fftforge /usr/local/bin/fftforge
USER 10001
ENTRYPOINT ["/usr/local/bin/fftforge"]
CMD ["help"]
