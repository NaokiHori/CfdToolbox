IMAGE := komainu

help:
	@echo "help        : show this message"
	@echo "build-image : build docker image"
	@echo "check       : clippy and rustfmt check"
	@echo "clean       : clean-up named volumes"
	@echo "run         : run application to render document"
	@echo "view        : launch markdown viewer"

build-image:
	docker build -t $(IMAGE) .

check:
	docker run \
    --rm \
    -v $(IMAGE)-cargo:/app/.cargo \
    -v $(IMAGE)-target:/app/target \
    -v ${PWD}/Cargo.lock:/app/Cargo.lock:ro \
    -v ${PWD}/Cargo.toml:/app/Cargo.toml:ro \
    -v ${PWD}/src:/app/src \
    $(IMAGE) \
    sh -c "cargo clippy --all-targets && cargo fmt"

exec:
	docker run \
    --rm \
    -it \
    -v ${PWD}/Cargo.lock:/app/Cargo.lock \
    -v ${PWD}/Cargo.toml:/app/Cargo.toml:ro \
    -v ${PWD}/src:/app/src \
    $(IMAGE) \
    sh

run:
	mkdir -p output
	docker run \
    --rm \
    -v $(IMAGE)-cargo:/app/.cargo \
    -v $(IMAGE)-target:/app/target \
    -v ${PWD}/Cargo.lock:/app/Cargo.lock:ro \
    -v ${PWD}/Cargo.toml:/app/Cargo.toml:ro \
    -v ${PWD}/src:/app/src:ro \
    -v ${PWD}/template:/app/template:ro \
    -v ${PWD}/output:/app/output \
    $(IMAGE) \
    cargo run --release --locked

clean:
	docker volume rm -f $(IMAGE)-cargo $(IMAGE)-target

view:
	docker run \
    --cap-drop ALL \
    --security-opt no-new-privileges \
    --rm \
    -d \
    -p 127.0.0.1:8080:8080 \
    --name my-markdown-viewer \
    -v "${PWD}/output":/docs:ro \
    naokihori/my-markdown-viewer:latest

.PHONY: help build-image check run view
