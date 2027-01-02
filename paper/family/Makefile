# Build the paper on the family of discretely self-similar solutions: needs tectonic, and cairosvg for the figures.
FIGS = echo.pdf six.pdf modesfour.pdf family.pdf separate.pdf steps.pdf law.pdf passages.pdf curves.pdf spiral.pdf derived.pdf
dss_family.pdf: main.tex values.tex $(FIGS)
	tectonic -X compile main.tex
	cp main.pdf dss_family.pdf

values.tex: make_values.py ../../hp/data/solutions_all_D.csv
	python3 make_values.py

$(FIGS:.pdf=.svg): plot_figures.py ../../hp/data/solutions_all_D.csv ../../solver/newmath/cone_field.csv ../../solver/newmath/flow_period_walk6.csv ../../solver/inner_conv/data/ladder_law_shapes.csv ../../solver/inner_conv/data/tail_resonances.csv
	python3 plot_figures.py

%.pdf: %.svg
	python3 ../svg2pdf.py $< $@

check: main.tex values.tex
	python3 make_values.py --check
	python3 plot_figures.py --check
	python3 check_paper.py
	cmp anc/solution_harmonics.csv ../../solver/newmath/solution_harmonics.csv
	python3 anc/example.py

clean:
	rm -f main.aux main.log main.out main.pdf

.PHONY: check clean
