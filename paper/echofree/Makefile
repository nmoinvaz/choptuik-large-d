# Build the paper on echo-free solutions: needs tectonic, and cairosvg for the figures.
echofree.pdf: main.tex members.pdf rough_part.pdf formula.pdf
	tectonic -X compile main.tex
	cp main.pdf echofree.pdf

members.svg: plot_members.py
	python3 plot_members.py

rough_part.svg: plot_rough_part.py
	python3 plot_rough_part.py

formula.svg: plot_formula.py
	python3 plot_formula.py

%.pdf: %.svg
	python3 ../svg2pdf.py $< $@

check: main.tex
	python3 check_paper.py

clean:
	rm -f main.aux main.log main.out main.pdf

.PHONY: check clean
