# Build the paper on the reversals of the field: needs tectonic, and cairosvg for the figures.
FIGS = rest.pdf same.pdf exact.pdf speed.pdf area.pdf plane.pdf residue.pdf scaled.pdf peaks.pdf
dss_reversal.pdf: main.tex values.tex $(FIGS)
	tectonic -X compile main.tex
	cp main.pdf dss_reversal.pdf

values.tex: make_values.py ../../solver/newmath/scalar_waves_rates.csv
	python3 make_values.py

$(FIGS:.pdf=.svg): plot_figures.py ../../solver/newmath/scalar_waves_rates.csv
	python3 plot_figures.py

%.pdf: %.svg
	python3 ../svg2pdf.py $< $@

check: main.tex values.tex
	python3 make_values.py --check
	python3 plot_figures.py --check
	python3 check_paper.py

clean:
	rm -f main.aux main.log main.out main.pdf

.PHONY: check clean
