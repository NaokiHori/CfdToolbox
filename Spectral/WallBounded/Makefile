CC     := cc
CFLAG  := -std=c99 -Wall -Wextra -Wpedantic -O3 -DNDIMS=2#-fopenmp
INC    := -Iinclude
LIB    := -lm
SRCDIR := src
OBJDIR := obj
SRCS   := $(shell find $(SRCDIR) -type f -name "*.c")
OBJS   := $(patsubst %.c, $(OBJDIR)/%.o, $(SRCS))
DEPS   := $(patsubst %.c, $(OBJDIR)/%.d, $(SRCS))
TARGET := a.out
OUTDIR := output

help:
	@echo "all     : create \"$(TARGET)\""
	@echo "clean   : remove \"$(TARGET)\" and object files under \"$(OBJDIR)\""
	@echo "output  : create \"$(OUTDIR)\""
	@echo "datadel : clean-up \"$(OUTDIR)\""
	@echo "help    : show this message"

all: $(TARGET)

clean:
	$(RM) -r $(OBJDIR) $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAG) -o $@ $^ $(LIB)

$(OBJDIR)/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(CFLAG) -MMD $(INC) -c $< -o $@

output:
	@mkdir -p $(OUTDIR)/log
	@mkdir -p $(OUTDIR)/save
	@mkdir -p $(OUTDIR)/image

datadel:
	@rm -rf $(OUTDIR)
	@make output

-include $(DEPS)

.PHONY : help all clean output datadel

