# Build the paper on the echoing solution at large D: needs tectonic, and cairosvg for the figure.
dss_math.pdf: main.tex branches.pdf curve.pdf
	tectonic -X compile main.tex
	cp main.pdf dss_math.pdf

branches.svg: plot_branches.py ../../hp/data/solutions_all_D.csv
	python3 plot_branches.py

curve.svg: plot_curve.py ../../solver/inner_conv/data/ladder_inf_center.csv
	python3 plot_curve.py

%.pdf: %.svg
	python3 ../svg2pdf.py $< $@

check: main.tex
	python3 check_paper.py

clean:
	rm -f main.aux main.log main.out main.pdf

.PHONY: check clean
