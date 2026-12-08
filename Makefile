###########################
#     系统与编译配置
###########################

# 采用 cmd / powershell 执行命令，并采用 gcc（默认系统安装了某种形式的 gcc）进行编译
#
# 重要：本工程所有路径都写成相对路径。
# mingw32-make 在 Windows 下把含中文的绝对路径传给 cmd 时会按 ANSI 码页转码，
# 导致 mkdir 之类的内建命令收到乱码而失败；相对路径则不受影响
# （cmd 由当前工作目录解析，中文目录名可正常工作）。
# 因此请始终在工程根目录执行 make；若从别处调用，请用 make -C <工程根>。

SHELL := C:/Windows/System32/cmd.exe
.SHELLFLAGS := /c

###########################
#         路径
###########################

BUILD_DIR     := build
RUN_DIR       := run

SOURCE_DIR    := source

LINESPACE_INCLUDE_DIR := $(SOURCE_DIR)/linspace/include
MAIN_INCLUDE_DIR      := $(SOURCE_DIR)/main/include

# 源文件列表：编译时从源码树读取，新增文件无需修改此文件
LINESPACE_SRC_FILES   := $(wildcard $(SOURCE_DIR)/linspace/src/*.c)
MAIN_SRC_FILES        := $(wildcard $(SOURCE_DIR)/main/src/*.c)

# 目标文件：保留子目录名，避免两个模块同名 .c 冲突
LINESPACE_OBJ_FILES   := $(patsubst $(SOURCE_DIR)/%,$(BUILD_DIR)/%.o,$(LINESPACE_SRC_FILES))
MAIN_OBJ_FILES        := $(patsubst $(SOURCE_DIR)/%,$(BUILD_DIR)/%.o,$(MAIN_SRC_FILES))

# 头文件依赖（自动生成 .d，改了头文件会触发重编）
LINESPACE_DEP_FILES   := $(LINESPACE_OBJ_FILES:.o=.d)
MAIN_DEP_FILES        := $(MAIN_OBJ_FILES:.o=.d)

###########################
#        编译选项
###########################

CC       := gcc
AR       ?= ar
# 优化等级可覆盖：make OPT=-O0 / make OPT=-O3
OPT      ?= -O2
CFLAGS   := -std=c11 $(OPT) -Wall -Wextra -I$(LINESPACE_INCLUDE_DIR) -I$(MAIN_INCLUDE_DIR)
LDFLAGS  :=
LDLIBS   := -lm

# 硬件 FMA：x86-64 上的 gcc 都支持 -mfma，打开后 ds_2 的 fma() 是单条指令。
# 非 x86 平台请用 make HAVE_FMA=0；此时 ds_2 走 libm 软实现，会明显变慢。
# 不使用 -march=native，保证可执行文件能在同架构的其他机器上运行。
HAVE_FMA ?= 1
ifeq ($(HAVE_FMA),1)
CFLAGS   += -mfma
else
$(info 提示：已关闭 -mfma，linspace_ds_2 将使用软件 fma，性能测试会偏慢。)
endif

# quadmath：主程序用 __float128 做高精度参考值。
# 不想依赖它时，执行 make HAVE_QUADMATH=0，main.c 会自动回退 long double。
HAVE_QUADMATH ?= 1
ifeq ($(HAVE_QUADMATH),1)
CFLAGS   += -DHAVE_QUADMATH=1
LDLIBS   += -lquadmath
else
CFLAGS   += -DHAVE_QUADMATH=0
endif

###########################
#        文件目标
###########################

# 编译任意 .c -> .o，并生成 .d 依赖
$(BUILD_DIR)/%.c.o: $(SOURCE_DIR)/%.c
	@cmd /c "if not exist $(subst /,\,$(dir $@)) mkdir $(subst /,\,$(dir $@))"
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

# bench.c 单独关掉自动向量化，否则循环会被 4 路 SIMD 化，
# 测到的就不是被调函数本身的耗时了。
$(BUILD_DIR)/main/src/bench.c.o: CFLAGS += -fno-tree-vectorize -fno-tree-slp-vectorize

# 静态库：主程序不依赖运行期 DLL 搜索路径
$(BUILD_DIR)/liblinspace.a: $(LINESPACE_OBJ_FILES)
	$(AR) rcs $@ $^

# 主程序
$(RUN_DIR)/main.exe: $(MAIN_OBJ_FILES) $(BUILD_DIR)/liblinspace.a
	@cmd /c "if not exist $(subst /,\,$(dir $@)) mkdir $(subst /,\,$(dir $@))"
	$(CC) $(LDFLAGS) $^ -o $@ $(LDLIBS)

###########################
#         伪目标
###########################

.PHONY: linespace main all run rebuild rerun clean

linespace: $(BUILD_DIR)/liblinspace.a

main: $(RUN_DIR)/main.exe

all: main

run: all
	@cd /d $(RUN_DIR) && main.exe > test_result.txt

rebuild:
	$(MAKE) --no-print-directory clean
	$(MAKE) --no-print-directory all

rerun:
	$(MAKE) --no-print-directory clean
	$(MAKE) --no-print-directory run

clean:
	@cmd /c "rd /s /q $(subst /,\,$(BUILD_DIR)) 2>nul & rd /s /q $(subst /,\,$(RUN_DIR)) 2>nul & echo clean done"

# 头文件依赖：只对已存在的 .d 生效
-include $(LINESPACE_DEP_FILES) $(MAIN_DEP_FILES)
