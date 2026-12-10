OCTAVE ?= octave-cli
GUI_OCTAVE ?= octave
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
CLI = $(OCTAVE) --quiet --no-init-file
HEADLESS = $(CLI) --no-window-system --eval

.PHONY: doctor test verify benchmark demo gallery studio
doctor:
	$(CLI) --eval "startup; doctor();"

test:
	$(HEADLESS) "startup; run_all_tests();"

verify:
	$(HEADLESS) "startup; run_verification();"

benchmark:
	$(HEADLESS) "startup; benchmark_poisson(); benchmark_advection(); benchmark_cavity(); benchmark_cylinder(); grid_convergence();"

demo:
	$(HEADLESS) "run_fluidlab('taylor_green');"

gallery:
	$(CLI) --eval "startup; generate_gallery();"

studio:
	$(GUI_OCTAVE) --gui --quiet --no-init-file --persist --eval "startup; launch_studio();"
