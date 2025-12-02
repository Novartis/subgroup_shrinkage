# makefile written using https://yuukidach.github.io/p/makefile-for-projects-with-subdirectories/ as template 

TARGET = all

OUTDIR = ./build

# shared R sources
SRCDIR = ./R ./reports ./*_analysis/R
##DIR_OBJ = ./obj

OUTDIR_ABS=$(abspath $(OUTDIR))
PROJROOT_ABS=$(abspath .)

R_SRCS = $(wildcard _targets*R $(foreach fd, $(SRCDIR), $(fd)/*.R))
STAN_SRCS = $(wildcard $(foreach fd, $(SRCDIR), $(fd)/*.stan))
QMD_SRCS = $(wildcard $(foreach fd, $(SRCDIR), $(fd)/*.qmd))

SRCS = $(R_SRCS) $(QMD_SRCS) $(STAN_SRCS)
NODIR_SRC = $(notdir $(SRCS))

TAR_PROJECT ?= main
export TAR_PROJECT

RCMD ?= `R RHOME`/bin/R -q

FAKE_ANALYSES ?= $(wildcard fake*_analysis)
FAKE_ANALYSES_PIPELINES = $(foreach ana, $(FAKE_ANALYSES), $(ana)/_targets-$(TAR_PROJECT).tar_pipeline)

ANALYSES ?= $(filter-out $(FAKE_ANALYSES), $(wildcard *_analysis))
ANALYSES_PIPELINES = $(foreach ana, $(ANALYSES), $(ana)/_targets-$(TAR_PROJECT).tar_pipeline)

# 


PHONY += fake

fake : $(FAKE_ANALYSES_PIPELINES)

# the static rule below makes each pipeline depend on the
# pipeline specific R files
## see https://www.gnu.org/software/make/manual/make.html#Secondary-Expansion
.SECONDEXPANSION:
$(FAKE_ANALYSES_PIPELINES) : %-$(TAR_PROJECT).tar_pipeline : $(R_SRCS) $(QMD_SRCS) $$(wildcard $$(@D)/R/*.R) $$(wildcard $$(@D)/reports/*.qmd)

# tell makefile how to turn a sub-directory with a pipeline into it's
# results
%-$(TAR_PROJECT).tar_pipeline : %.R 
	@install -d $(@D)/reports
	$(R_CMD_PREFIX) $(RCMD) -e 'source("R/utils_targets.R")' -e 'setwd("$(@D)")' -e 'configure_targets("$(@D)")' -e 'targets::tar_make()'
	@echo "Finished $(@F) `date` at" > $@


# 

##
# Debug target that allows you to print a variable
##
print-%  : ; @echo $* = $($*)


PHONY += clean
clean:
	rm -f $(ANALYSES_PIPELINES)
	rm -rf build

PHONY += clean-all
clean-all: clean
	@echo "Cleaning targets caches..."
	@for pipeline in $(ANALYSES) $(FAKE_ANALYSES); do \
		echo "$$pipeline"; \
		$(RCMD) -e "setwd(\"$$pipeline\")" -e "targets::tar_destroy()"; \
	done

PHONY += remake
remake: clean all

PHONY += clean-fake
clean-fake:
	rm -f $(FAKE_ANALYSES_PIPELINES)

PHONY += remake-fake
remake-fake: clean-fake fake

.PHONY = $(PHONY)
