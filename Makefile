.PHONY: build test demo workflow
build:
	cargo build --release --locked

test: build
	python3 -m unittest discover -s tests -v

demo: build
	python3 python/simulate.py build/demo --loci 100 --depth 2500
	python3 python/benchmark.py build/demo/observations.tsv target/release/cfguard build/demo-results --repeats 7

workflow:
	mkdir -p build
	nextflow run main.nf -resume
