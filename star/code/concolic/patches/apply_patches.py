#!/usr/bin/env python3
"""Source patches applied to SymQEMU / symcc-rt before the build (exact-text replacements; the build stops when an
anchor is not found, so a moved upstream cannot be patched silently wrong).

usage: apply_patches.py <symqemu source root>

P0  build fix.  Oracle Linux 9's <sched.h> already provides struct sched_attr (via linux/sched/types.h); QEMU 9.1
    defines its own copy with the same layout -> "redefinition of struct sched_attr".  Keep QEMU's copy only when the
    system headers have none.
P1  close hook.  The runtime remembers the descriptor of the input file (SYMCC_INPUT_FILE) but upstream SymQEMU never
    tells it when the guest closes that descriptor.  STAR and rustar open many files; once the input is closed the
    kernel hands the same descriptor number to the next file that is opened, and every byte read from *that* file
    would be declared symbolic input at offsets behind the real input (the generated test cases then grow by the
    contents of unrelated files).  The patch forwards close() to the runtime, which forgets the descriptor.
P2  pread64 hook.  read() is the only data syscall upstream marks symbolic; pread64 on the input descriptor is
    forwarded as well (offset taken from the call, file position untouched).
P3  vector broadcast of a symbolic byte/word.  helper_sym_load_and_duplicate_into_vec loads an element of 8/16/32/64
    bits and passes it to helper_sym_duplicate_value_into_vec, which asserts that the expression is 32 or 64 bits
    wide -> SymQEMU aborts on the first vpbroadcastb/w of input data (STAR on a GTF: after 3 s).  The code below the
    assertion handles every width, so the assertion is relaxed to "at most 64 bits".
P4  tcg_gen_dup_i64_vec / tcg_gen_dup_i32_vec pass (vece, vector size) to that helper, which expects
    (vector size, vece) -> assertion failure whenever such an op is translated.  Arguments put in the right order.
P5  conditional moves.  Upstream master calls helper_sym_movcond_* BEFORE the movcond op and passes the stale value
    of the destination as "is_taken": the path constraint is pushed with an arbitrary direction, the result expression
    is (v1 & m) ^ (v2 & m) instead of a select, and the helper dereferences NULL when the condition is concrete but a
    value is symbolic ("QEMU internal SIGSEGV {code=MAPERR, addr=0x14}", in 4 of the first 6 STAR / rustar runs).
    Replaced by the scheme of the original SymQEMU: an instrumented setcond pushes the path constraint with the real
    outcome, then the expression of the selected value is chosen with a concrete movcond on the expression temps
    (the 32-bit variant compared zero-extended operands, wrong for signed conditions; it now tests the setcond result).
P6  negsetcond.  On x86-64 hosts tcg_gen_negsetcond_* emits the raw op without any symbolic handling, so the
    destination keeps whatever (stale) expression it had.  Use the generic setcond + neg expansion, both of which are
    instrumented.
"""
import sys, pathlib

root = pathlib.Path(sys.argv[1])
PATCHES = [
    # ---------------------------------------------------------------- P0
    ("linux-user/syscall.c",
     "/* sched_attr is not defined in glibc */\nstruct sched_attr {\n",
     "/* sched_attr is not defined in glibc */\n#ifndef SCHED_ATTR_SIZE_VER0 /* srf patch P0: system headers define it */\n"
     "#define SRF_OWN_SCHED_ATTR 1\n#endif\n#ifdef SRF_OWN_SCHED_ATTR\nstruct sched_attr {\n"),
    ("linux-user/syscall.c",
     "    uint32_t sched_util_min;\n    uint32_t sched_util_max;\n};\n#define __NR_sys_sched_getattr __NR_sched_getattr\n",
     "    uint32_t sched_util_min;\n    uint32_t sched_util_max;\n};\n#endif\n#define __NR_sys_sched_getattr __NR_sched_getattr\n"),
    # ---------------------------------------------------------------- P1/P2: declarations in linux-user/syscall.c
    ("linux-user/syscall.c",
     "uint64_t lseek64_symbolized(int fd, uint64_t offset, int whence);\n",
     "uint64_t lseek64_symbolized(int fd, uint64_t offset, int whence);\n"
     "int close_symbolized(int fd);                       /* srf patch P1 */\n"
     "ssize_t pread64_symbolized(int fildes, void *buf, size_t nbyte, uint64_t offset); /* srf patch P2 */\n"),
    ("linux-user/syscall.c",
     "    case TARGET_NR_close:\n        fd_trans_unregister(arg1);\n        return get_errno(close(arg1));\n",
     "    case TARGET_NR_close:\n        fd_trans_unregister(arg1);\n        return get_errno(close_symbolized(arg1)); /* srf patch P1 */\n"),
    ("linux-user/syscall.c",
     "        ret = get_errno(pread64(arg1, p, arg3, target_offset64(arg4, arg5)));\n",
     "        ret = get_errno(pread64_symbolized(arg1, p, arg3, target_offset64(arg4, arg5))); /* srf patch P2 */\n"),
    # ---------------------------------------------------------------- P3
    ("accel/tcg/tcg-runtime-sym-vec.c",
     "    g_assert(_sym_bits_helper(value_expression) == 32 || _sym_bits_helper(value_expression) == 64);\n\n    void *resized_value_expr;\n",
     "    g_assert(_sym_bits_helper(value_expression) <= 64); /* srf patch P3: 8/16-bit elements arrive from dupm */\n\n    void *resized_value_expr;\n"),
    # ---------------------------------------------------------------- P4
    ("tcg/tcg-op-vec.c",
     "    gen_helper_sym_duplicate_value_into_vec(tcgv_vec_expr(r), tcgv_i64_expr(a), tcg_constant_i64(vece), tcg_constant_i64(vec_size(r)));\n",
     "    gen_helper_sym_duplicate_value_into_vec(tcgv_vec_expr(r), tcgv_i64_expr(a), tcg_constant_i64(vec_size(r)), tcg_constant_i64(vece)); /* srf patch P4 */\n"),
    ("tcg/tcg-op-vec.c",
     "    gen_helper_sym_duplicate_value_into_vec(tcgv_vec_expr(r), tcgv_i32_expr(a), tcg_constant_i64(vece), tcg_constant_i64(vec_size(r)));\n",
     "    gen_helper_sym_duplicate_value_into_vec(tcgv_vec_expr(r), tcgv_i32_expr(a), tcg_constant_i64(vec_size(r)), tcg_constant_i64(vece)); /* srf patch P4 */\n"),
    # ---------------------------------------------------------------- P5 (32-bit movcond)
    ("tcg/tcg-op.c",
     """        /* Generate a setcond for effects in the symbolic backend */
        TCGv_i32 cond_result_temp = tcg_temp_new_i32();
        tcg_gen_setcond_i32(cond, cond_result_temp, c1, c2);
        tcg_temp_free_i32(cond_result_temp);

        /* Perform a movcond on the symbolic expressions, using the same
         * condition (but extended to 64 bits) */
        TCGv_i64 c1_tmp = tcg_temp_new_i64();
        TCGv_i64 c2_tmp = tcg_temp_new_i64();
        tcg_gen_op2(INDEX_op_extu_i32_i64,
                    tcgv_i64_arg(c1_tmp), tcgv_i32_arg(c1));
        tcg_gen_op2(INDEX_op_extu_i32_i64,
                    tcgv_i64_arg(c2_tmp), tcgv_i32_arg(c2));
        tcg_gen_op6i_i64(INDEX_op_movcond_i64,
                         tcgv_i32_expr_num(ret),
                         c1_tmp, c2_tmp,
                         tcgv_i32_expr_num(v1),
                         tcgv_i32_expr_num(v2),
                         cond);
        tcg_temp_free_i64(c1_tmp);
        tcg_temp_free_i64(c2_tmp);

        gen_helper_sym_movcond_i32(
                tcgv_i32_expr(ret), tcg_env,
                c1, tcgv_i32_expr(c1),
                c2, tcgv_i32_expr(c2),
                v1, tcgv_i32_expr(v1),
                v2, tcgv_i32_expr(v2),
                tcg_constant_i32(cond),
                ret);
        tcg_gen_op6i_i32(INDEX_op_movcond_i32, ret, c1, c2, v1, v2, cond);
""",
     """        /* srf patch P5: the instrumented setcond pushes the path constraint with the
         * real outcome; the expression of the selected value is then chosen with a
         * concrete movcond on the expression temps, keyed on that outcome */
        TCGv_i32 cond_result_temp = tcg_temp_new_i32();
        TCGv_i64 cond_result_64 = tcg_temp_new_i64();
        tcg_gen_setcond_i32(cond, cond_result_temp, c1, c2);
        tcg_gen_op2(INDEX_op_extu_i32_i64,
                    tcgv_i64_arg(cond_result_64), tcgv_i32_arg(cond_result_temp));
        tcg_gen_op6i_i64(INDEX_op_movcond_i64,
                         tcgv_i32_expr_num(ret),
                         cond_result_64, tcg_constant_i64(0),
                         tcgv_i32_expr_num(v1),
                         tcgv_i32_expr_num(v2),
                         TCG_COND_NE);
        tcg_temp_free_i64(cond_result_64);
        tcg_temp_free_i32(cond_result_temp);

        tcg_gen_op6i_i32(INDEX_op_movcond_i32, ret, c1, c2, v1, v2, cond);
"""),
    # ---------------------------------------------------------------- P5 (64-bit movcond)
    ("tcg/tcg-op.c",
     """        gen_helper_sym_movcond_i64(
                tcgv_i64_expr(ret), tcg_env,
                c1, tcgv_i64_expr(c1),
                c2, tcgv_i64_expr(c2),
                v1, tcgv_i64_expr(v1),
                v2, tcgv_i64_expr(v2),
                tcg_constant_i32(cond),
                ret);
        tcg_gen_op6i_i64(INDEX_op_movcond_i64, ret, c1, c2, v1, v2, cond);
""",
     """        /* srf patch P5: see tcg_gen_movcond_i32 */
        TCGv_i64 cond_result_temp = tcg_temp_new_i64();
        tcg_gen_setcond_i64(cond, cond_result_temp, c1, c2);
        tcg_gen_op6i_i64(INDEX_op_movcond_i64,
                         tcgv_i64_expr_num(ret),
                         cond_result_temp, tcg_constant_i64(0),
                         tcgv_i64_expr_num(v1),
                         tcgv_i64_expr_num(v2),
                         TCG_COND_NE);
        tcg_temp_free_i64(cond_result_temp);

        tcg_gen_op6i_i64(INDEX_op_movcond_i64, ret, c1, c2, v1, v2, cond);
"""),
    # ---------------------------------------------------------------- P6
    ("tcg/tcg-op.c",
     "    } else if (TCG_TARGET_HAS_negsetcond_i32) {\n        tcg_gen_op4i_i32(INDEX_op_negsetcond_i32, ret, arg1, arg2, cond);\n    } else {\n",
     "    } else { /* srf patch P6: always the instrumented expansion */\n"),
    ("tcg/tcg-op.c",
     "    } else if (TCG_TARGET_HAS_negsetcond_i64) {\n        tcg_gen_op4i_i64(INDEX_op_negsetcond_i64, ret, arg1, arg2, cond);\n    } else if (TCG_TARGET_REG_BITS == 32) {\n",
     "    } else if (TCG_TARGET_REG_BITS == 32) { /* srf patch P6: never the raw negsetcond op */\n"),
    # ---------------------------------------------------------------- runtime side
    ("subprojects/symcc-rt/src/LibcWrappers.cpp",
     "ssize_t SYM(read)(int fildes, void *buf, size_t nbyte) {\n",
     "// srf patch P1: forget the input descriptor when it is closed (the number is reused by later files)\n"
     "int SYM(close)(int fildes) {\n"
     "  if (fildes >= 0 && fildes == inputFileDescriptor)\n"
     "    inputFileDescriptor = -1;\n"
     "  return close(fildes);\n"
     "}\n\n"
     "// srf patch P2: positional read of the input file\n"
     "ssize_t SYM(pread64)(int fildes, void *buf, size_t nbyte, uint64_t offset) {\n"
     "  auto result = pread64(fildes, buf, nbyte, offset);\n"
     "  _sym_set_return_expression(nullptr);\n"
     "  if (result <= 0 || buf == nullptr)\n"
     "    return result;\n"
     "  if (fildes == inputFileDescriptor) {\n"
     "    _sym_make_symbolic(buf, result, offset);\n"
     "  } else if (!isConcrete(buf, result)) {\n"
     "    ReadWriteShadow shadow(buf, result);\n"
     "    std::fill(shadow.begin(), shadow.end(), nullptr);\n"
     "  }\n"
     "  return result;\n"
     "}\n\n"
     "ssize_t SYM(read)(int fildes, void *buf, size_t nbyte) {\n"),
]
for rel, old, new in PATCHES:
    p = root / rel
    s = p.read_text()
    n = s.count(old)
    if n != 1:
        sys.exit(f"apply_patches: anchor found {n} times (expected 1) in {rel}:\n{old}")
    p.write_text(s.replace(old, new))
    print(f"patched {rel}: {old.strip().splitlines()[0][:70]}")
