#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#	装置		:	AMT 気温メッシュ解析（ビルド定義）
#	ファイル名	:	Makefile
#	目的		:	Git Bash から、Windows 版と Linux 版をビルドする入口（GNU make）
#	使い方		:	make win-rel | win-dev | win-dbg | linux-rel | linux-dev | linux-dbg
#					パスは make の引数か、同じ場所の local.mk（git 管理外）で変えられる
#					例: make win-rel VCPKG_ROOT=D:/vcpkg
#	作成		:	2026/12/29	渡辺　裕朗
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
-include local.mk

JOBS		?= 8
WSL_DISTRO	?= Ubuntu
CFG			?= my.cfg

WIN			:= win-rel win-dev win-dbg
LINUX		:= linux-rel linux-dev linux-dbg

SRCS		:= amt AnalConfig AnalCore Output OutputRaster Interpolation OpticalFlow Nifsq8 HsOutputPNG

.PHONY: help run clean check-win check-linux $(WIN) $(LINUX)
.DEFAULT_GOAL := help
.DELETE_ON_ERROR:

help:
	@echo "make win-rel | win-dbg       build for Windows (bin_win/, bin_win/debug/)"
	@echo "make linux-rel | linux-dbg   build for Linux, in WSL on Windows (bin_linux/, bin_linux/debug/)"
	@echo "make win-dev | linux-dev     same options as rel, for testing (bin_win/amt_dev.exe, bin_linux/amt_dev)"
	@echo "make run CFG=my.cfg         build the release version and run it"
	@echo "make clean                   delete object files in build/"
	@echo "paths: VCPKG_ROOT=C:/vcpkg  LLVM_ROOT=(auto: Visual Studio)  JOBS=8  WSL_DISTRO=Ubuntu"
	@echo "       set them on the command line or in local.mk"

# 中間ファイルだけを消す。実行ファイルは残す
clean:
	$(RM) $(foreach c,$(WIN) $(LINUX),$(foreach s,$(SRCS),build/$(c)/$(s).obj build/$(c)/$(s).o build/$(c)/$(s).d) build/$(c)/amt.res)

ifeq ($(OS),Windows_NT)
#==============================================================================
# Windows（clang-cl）
#==============================================================================
# オプションを「/」で始めると、Git Bash がパスと見なして書き換えるので「-」で始める。
# Windows 版の make は引数の中の「"」を壊すので、引用符が要る値は使わない
VCPKG_ROOT	?= C:/vcpkg
# バックスラッシュや /c/... の形で渡されても、C:/... に直す
VCPKG		:= $(shell cygpath -m '$(VCPKG_ROOT)')
STATIC		:= $(VCPKG)/installed/x64-windows-static
DYNAMIC		:= $(VCPKG)/installed/x64-windows

# clang-cl の場所。指定がなければ、Visual Studio の「C++ Clang ツール」を探す
VSWHERE		:= C:/Program Files (x86)/Microsoft Visual Studio/Installer/vswhere.exe
ifndef LLVM_ROOT
VS_ROOT		:= $(shell '$(VSWHERE)' -latest -products '*' -property installationPath 2>/dev/null | tr -d '\r' | tr '\134' '/')
LLVM_ROOT	:= $(VS_ROOT)/VC/Tools/Llvm/x64
endif
LLVM		:= $(shell cygpath -m '$(LLVM_ROOT)')

# INCLUDE と LIB は、古い Visual C++ を指していることがあるので外して呼ぶ
CLEAN_ENV	:= env -u INCLUDE -u LIB -u include -u lib
CXX_WIN		:= $(CLEAN_ENV) '$(LLVM)/bin/clang-cl.exe'

CXXFLAGS_WIN	:= -nologo -std:c++17 -arch:AVX512 -openmp -utf-8 \
	-DNOMINMAX -DWIN32_LEAN_AND_MEAN -D_CRT_SECURE_NO_WARNINGS -DPNG_STATIC -DZLIB_STATIC \
	-DBUILD_PROJ_DIR='$(DYNAMIC)/share/proj' \
	-Isrc -Isrc_ext -I'$(STATIC)/include' -I'$(DYNAMIC)/include'

# 静的版の zlib は、vcpkg の版によって名前が違う（新しい版は zs.lib）
ZLIB_LIB	:= $(shell test -f '$(STATIC)/lib/zs.lib' && echo zs.lib || echo zlib.lib)

# netcdf.lib は静的版もあるので、DLL 版をフルパスで指定する
LDFLAGS_WIN	:= -libpath:'$(STATIC)/lib' -libpath:'$(DYNAMIC)/lib' -libpath:'$(LLVM)/lib' \
	libomp.lib libpng16.lib $(ZLIB_LIB) blosc2.lib gdal.lib pcre2-8.lib '$(DYNAMIC)/lib/netcdf.lib' \
	-manifest:no

# win-dev は win-rel と同じオプションで、出力先だけを変える（使用中の amt.exe を上書きせずにテストする）
win-rel win-dev:	OPT := -O2
win-rel win-dev:	LDOPT :=
# CRT とライブラリは Release と同じものを使う（最適化を切り、デバッグ情報を付けるだけ）
win-dbg:	OPT := -Od -Z7
win-dbg:	LDOPT := -debug

win-rel:	bin_win/amt.exe
win-dev:	bin_win/amt_dev.exe
win-dbg:	bin_win/debug/amt.exe

# 引数: 1=構成名 2=実行ファイル
define WIN_RULES
build/$(1)/%.obj: src/%.cpp Makefile | check-win
	@mkdir -p $$(@D)
	$$(CXX_WIN) -c $$(CXXFLAGS_WIN) $$(OPT) -clang:-MMD -clang:-MF$$(@:.obj=.d) -Fo$$@ $$<

build/$(1)/amt.res: src/amt.rc src/amt.manifest | check-win
	@mkdir -p $$(@D)
	'$$(LLVM)/bin/llvm-rc.exe' -I src -fo $$@ $$<

$(2): $(SRCS:%=build/$(1)/%.obj) build/$(1)/amt.res
	@mkdir -p $$(@D)
	$$(CXX_WIN) -nologo -fuse-ld=lld $$^ -Fe$$@ -link $$(LDFLAGS_WIN) $$(LDOPT)
	@echo "=> $$@"

-include $(SRCS:%=build/$(1)/%.d)
endef
$(eval $(call WIN_RULES,win-rel,bin_win/amt.exe))
$(eval $(call WIN_RULES,win-dev,bin_win/amt_dev.exe))
$(eval $(call WIN_RULES,win-dbg,bin_win/debug/amt.exe))

# Windows 版の make は日本語の引数を壊すので、表示は英語にする
check-win:
	@test -x '$(LLVM)/bin/clang-cl.exe' || { echo 'clang-cl not found in $(LLVM)/bin : install "C++ Clang tools" of Visual Studio, or set LLVM_ROOT'; exit 1; }
	@test -f '$(DYNAMIC)/lib/gdal.lib' -a -f '$(STATIC)/lib/libpng16.lib' || { echo 'libraries not found in $(VCPKG)/installed : see docs/03_build.md, or set VCPKG_ROOT'; exit 1; }

# DLL の場所を PATH に加えて実行する。例: make run CFG=my.cfg
run: win-rel
	PATH="$$(cygpath -u '$(DYNAMIC)/bin'):$$PATH" bin_win/amt.exe '$(CFG)'

# WSL の中で、同じ Makefile の同じ名前を作る
$(LINUX):
	MSYS_NO_PATHCONV=1 wsl.exe -d $(WSL_DISTRO) -- make --no-print-directory $@ JOBS=$(JOBS) $(if $(CXX_LINUX),CXX_LINUX=$(CXX_LINUX))

else
#==============================================================================
# Linux（clang++ または g++）
#==============================================================================
# g++ で作るとき: make linux-rel CXX_LINUX=g++
CXX_LINUX	?= clang++
PKGS		:= gdal netcdf blosc2 libpng zlib libpcre2-8

# clang-cl の -arch:AVX512 と同じ命令セット（AVX-512 F/CD/BW/DQ/VL）
CXXFLAGS_LINUX	= -std=c++17 -march=x86-64-v4 -fopenmp -Isrc -Isrc_ext $(shell pkg-config --cflags $(PKGS))
LDFLAGS_LINUX	= -fopenmp $(shell pkg-config --libs $(PKGS))

linux-rel linux-dev:	OPT := -O2
linux-dbg:	OPT := -O0 -g

linux-rel:	bin_linux/amt
linux-dev:	bin_linux/amt_dev
linux-dbg:	bin_linux/debug/amt

define LINUX_RULES
build/$(1)/%.o: src/%.cpp Makefile | check-linux
	@mkdir -p $$(@D)
	$$(CXX_LINUX) -c $$(CXXFLAGS_LINUX) $$(OPT) -MMD -o $$@ $$<

$(2): $(SRCS:%=build/$(1)/%.o)
	@mkdir -p $$(@D)
	$$(CXX_LINUX) $$^ -o $$@ $$(LDFLAGS_LINUX)
	@echo "=> $$@"

-include $(SRCS:%=build/$(1)/%.d)
endef
$(eval $(call LINUX_RULES,linux-rel,bin_linux/amt))
$(eval $(call LINUX_RULES,linux-dev,bin_linux/amt_dev))
$(eval $(call LINUX_RULES,linux-dbg,bin_linux/debug/amt))

check-linux:
	@for p in $(PKGS); do pkg-config --exists $$p || { echo "$$p の開発用パッケージがない（docs/03_build.md の Linux の節）"; exit 1; }; done
	@echo '#include <omp.h>' | $(CXX_LINUX) -fopenmp -x c++ -fsyntax-only - 2>/dev/null || { echo "$(CXX_LINUX) で OpenMP が使えない（clang++ は libomp-dev が要る。または CXX_LINUX=g++）"; exit 1; }

run: linux-rel
	bin_linux/amt '$(CFG)'

$(WIN):
	@echo "$@ は Windows の Git Bash で実行する"; exit 1
endif

# -j の指定がなければ JOBS を使う
ifeq (,$(filter -j%,$(MAKEFLAGS)))
MAKEFLAGS	+= -j$(JOBS)
endif
