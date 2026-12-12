pdf:
	cd paper && latexmk -pdf -interaction=nonstopmode main.tex && cp main.pdf ../explicit_lp_fixedpoints.pdf

verify:
	python3 -I certificates/lists/check.py
	python3 -I certificates/ordered/check.py
	python3 -I certificates/signed_fp/check.py
	python3 -I certificates/signed_fp4/check.py
	python3 -I certificates/signed_lp/check.py
	python3 -I certificates/schedule/fp_exponent.py
	python3 -I certificates/schedule/lp_exponent.py
	cd certificates/transport && python3 envelopes/check.py

verify-v1:
	cd certificates/transport && python3 check.py && python3 suffix.py

clean:
	cd paper && latexmk -C main.tex
	find certificates -name __pycache__ -type d -prune -exec rm -rf {} +

.PHONY: pdf verify verify-v1 clean
