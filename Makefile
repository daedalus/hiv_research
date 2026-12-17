.PHONY: test lint tlc

test:
	python -m pytest -q

lint:
	lizard --CCN=15 -w src/

tlc:
	formal/run_tlc.sh
