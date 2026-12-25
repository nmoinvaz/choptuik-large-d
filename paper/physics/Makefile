# Build the paper on critical collapse over all D: needs tectonic, and cairosvg for the figures.
FIGS = delta_gamma.pdf near_three.pdf solutions.pdf
dss_physics.pdf: main.tex values.tex $(FIGS)
	tectonic -X compile main.tex
	cp main.pdf dss_physics.pdf

values.tex: make_values.py ../../hp/data/solutions_all_D.csv ../../hp/data/gamma_all.csv
	python3 make_values.py

$(FIGS:.pdf=.svg): plot_figures.py ../../hp/data/solutions_all_D.csv ../../hp/data/gamma_all.csv
	python3 plot_figures.py

%.pdf: %.svg
	python3 ../svg2pdf.py $< $@

check: main.tex values.tex
	python3 make_values.py --check
	python3 check_paper.py

clean:
	rm -f main.aux main.log main.out main.pdf

.PHONY: check clean
