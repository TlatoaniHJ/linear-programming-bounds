pdf:
	cd paper && latexmk -pdf -interaction=nonstopmode main.tex && cp main.pdf ../explicit_lp_fixedpoints.pdf

verify:
	cd certificates/transport && python3 check.py && python3 envelopes/check.py && python3 suffix.py

clean:
	cd paper && latexmk -C main.tex
	rm -rf certificates/transport/__pycache__ certificates/transport/envelopes/__pycache__

.PHONY: pdf verify clean
