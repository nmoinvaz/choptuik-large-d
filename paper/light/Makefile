# Build the paper on light rings and nonspherical instability: needs tectonic, and cairosvg for the figures.
FIGS = ring.pdf threshold.pdf echo.pdf rings.pdf last.pdf origin.pdf shapes.pdf wave.pdf every.pdf rates.pdf ends.pdf turns.pdf pairs.pdf
dss_light.pdf: main.tex values.tex $(FIGS)
	tectonic -X compile main.tex
	cp main.pdf dss_light.pdf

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
