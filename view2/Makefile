TARGETS:=70x70x30_small_9kp testrun internal_dipole_tracking grid70x70x30small_edd145
HEIGHT:=5
NPART:=9000

.PHONY: $(TARGETS)
PICKLEFILES:=$(addsuffix /time_evol_runs.pickle,$(TARGETS)) \
			 $(addsuffix /ground_seek_runs.pickle,$(TARGETS))

PICKLEFILES:=$(addprefix ./data/parsed/,$(PICKLEFILES))
.SECONDARY: $(PICKLEFILES)

all: $(TARGETS)

print:
	@echo $(PICKLEFILES)

$(TARGETS): %: ./img/%/re/E_of_t.pdf ./img/%/gs/converg.pdf ./img/%/comp/vdd_classic_vs_quant.pdf ./img/%/pot/V_ext.pdf ./img/%/gs3D/psi_init.pdf

./img/%/gs3D/psi_init.pdf: ./data/parsed/%/ground_seek_runs.pickle ./scripts/plot_vdd_compar.py | directory
	mkdir -p $(@D) 
	uv run ./scripts/plot_gs.py $< $(@D)

./img/%/pot/V_ext.pdf: ./data/parsed/%/ground_seek_runs.pickle ./data/parsed/%/time_evol_runs.pickle ./scripts/plot_vdd_compar.py | directory
	mkdir -p $(@D) 
	uv run ./scripts/plot_v_ext.py $(wordlist 1,2,$^) $(@D)

./img/%/comp/vdd_classic_vs_quant.pdf: ./data/parsed/%/time_evol_runs.pickle ./scripts/plot_vdd_compar.py ./config/%.conf | directory
	mkdir -p $(@D) 
	uv run ./scripts/plot_vdd_compar.py $< $(@D) \
		"$$(grep '^HEIGHT=' config/$*.conf | cut -d= -f2)" \
	    "$$(grep '^NPART=' config/$*.conf | cut -d= -f2)"

./img/%/re/E_of_t.pdf: ./data/parsed/%/time_evol_runs.pickle ./scripts/plot_time_evol.py | directory
	mkdir -p $(@D)
	uv run ./scripts/plot_time_evol.py $< $(@D)

./img/%/gs/converg.pdf: ./data/parsed/%/ground_seek_runs.pickle ./scripts/plot_ground_seek.py | directory
	mkdir -p $(@D)
	uv run ./scripts/plot_ground_seek.py $< $(@D)

./data/parsed/%/time_evol_runs.pickle: ./data/raw/%/time_evol ./scripts/parse_time_evol.py | directory
	mkdir -p $(@D)
	uv run ./scripts/parse_time_evol.py $</* $(@D)

./data/parsed/%/ground_seek_runs.pickle: ./data/raw/%/ground_seek ./scripts/parse_ground_seek.py| directory
	mkdir -p $(@D)
	uv run ./scripts/parse_ground_seek.py $</* $(@D)

directory:
	mkdir -p ./data/parsed/ ./img/ 
clean:
	rm -r ./data/parsed/ ./img/
