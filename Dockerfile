# syntax=docker/dockerfile:1

FROM gcc:13-bookworm AS build
WORKDIR /src
COPY . .
RUN make

FROM debian:bookworm-slim
RUN useradd --system --uid 10001 --no-create-home fourier-phantom
COPY --from=build /src/bin/fourier-phantom /usr/local/bin/fourier-phantom
USER 10001
ENTRYPOINT ["/usr/local/bin/fourier-phantom"]
CMD ["help"]
