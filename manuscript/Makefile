alignment.pdf: alignment.tex geometry.pdf flowchart.pdf
	pdflatex $<

geometry.pdf: geometry.svg
	inkscape -o $@ $<

flowchart.pdf: flowchart.svg
	inkscape -o $@ $<

# The panels in geometry.svg are created by geometry.py
# Incorporating those in the svg is a manual process in inkscape
