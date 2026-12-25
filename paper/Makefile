# Build the papers and run their checks: needs tectonic, and cairosvg for the figures. On macOS cairosvg finds Homebrew's
# cairo through DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib.
DIRS = math physics echofree

all check clean:
	for d in $(DIRS); do $(MAKE) -C $$d $(filter-out all,$@) || exit 1; done

.PHONY: all check clean
