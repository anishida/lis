#!/usr/bin/env python3
"""Generate lis_module.F90 from lis_module.F90.in and the public C headers.

Run it after changing a header or the template, and commit the result:

    python3 gen_lis_module.py            # rewrite lis_module.F90
    python3 gen_lis_module.py --check    # exit 1 if lis_module.F90 is stale

Building Lis does not need Python.
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
INC = HERE.parent.parent / "include"
HEADERS = """lis.h lis_matrix_graph.h lis_matrix_materialize.h
lis_matrix_operator.h lis_nullspace_candidates.h lis_nullspace_lift.h
lis_esolver_selection.h lis_esolver_config.h lis_solver_capabilities.h
lis_solver_options.h lis_omp_capacity.h""".split()

# Documented in the user guide, but declared only in an internal header
INTERNAL = {"lis_matrix.h": """lis_matrix_axpy lis_matrix_xpay
lis_matrix_axpyz lis_matrix_shift_diagonal lis_matrix_shift_matrix""".split()}

# C helpers of this module, defined in lisf_system.c
SHIMS = """
LIS_INT lis_fc_vector_create(LIS_Comm comm, LIS_VECTOR *vec);
LIS_INT lis_fc_matrix_create(LIS_Comm comm, LIS_MATRIX *A);
LIS_INT lis_fc_matrix_set_borrowed(LIS_MATRIX A);
"""

# No use from Fortran: varargs, C strings in and out, C memory management.
# lis_matrix_malloc_<format> hands out memory that only C code can give back;
# lis_matrix_import_csr covers the need. Whole headers that are left out:
# lis_krylov.h, lis_matrix_split_view.h, lis_condense_*.h, lis_snapshot.h.
SKIP = re.compile(r"""^(lis_printf|lis_free2|lis_debug_trace_func|lis_date
|lis_malloc|lis_calloc|lis_realloc|lis_is_malloc|lis_iesolver_destroy
|lis_initialize|lis_(vector|matrix)_create
|lis_matrix_set_value_(csr|new)        # declared, never defined
|lis_matrix_malloc_(?!csr$)\w+|lis_matrix_get_vbr_rowcol)$""", re.X)

# Bound privately as c_<name>; the public wrapper is in the template
WRAPPED = """lis_vector_duplicate lis_vector_destroy lis_vector_get_range
lis_vector_is_null lis_vector_set_external
lis_matrix_destroy lis_matrix_get_range
lis_matrix_set_blocksize lis_matrix_malloc_csr lis_matrix_set_csr
lis_matrix_set_csr_external lis_matrix_set_csr_values_external
lis_solver_destroy lis_esolver_destroy lis_solver_get_solvername
lis_solver_get_preconname lis_esolver_get_esolvername lis_free""".split()
BORROWED = ["lis_matrix_set_" + f for f in
            "csc msr dia ell jad bsr bsc vbr coo dns".split()]

# Arguments that may be NULL in C, by name or by (function, name)
OPTIONAL = {"policy", "action", "policy_A", "policy_B", "precon_policy",
            "precon_action", "seed", "initial", "diagonal", "upper", "stages",
            "partition", "reports", "reference_xyz",
            ("lis_matrix_get_user_row", "cols"),
            ("lis_matrix_get_user_row", "vals"),
            ("lis_matrix_find_node_groups", "node"),
            ("lis_solver_set_mfamg_node_map", "node"),
            ("lis_matrix_set_blocksize", "row"),
            ("lis_matrix_set_blocksize", "col"),
            ("lis_solver_classify_nullspace_candidates", "groups"),
            ("lis_fea_ap_session_bind", "p"),
            ("lis_solver_prepare_amg_coarse_basis_ex", "diagnostics")}
# Pointers to one value that C also reads
INOUT = {("lis_esolve", "evalue0"), ("lis_gesolve", "evalue0"),
         ("lis_matrix_get_user_row", "nnz"),
         ("lis_matrix_materialize_csr_cached", "cache"),
         ("lis_matrix_prepare_solver_matrix", "cache")}
# "T *x" arguments that are arrays, besides const ones
ARRAYS = {"solution", "eigenvector", "eigenvectors", "eigenvalues",
          "residuals", "dst", "reports",
          ("lis_matrix_get_user_row", "cols"),
          ("lis_matrix_get_user_row", "vals"),
          ("lis_matrix_connected_components", "labels"),
          ("lis_matrix_find_node_groups", "group")}
ARRAY_FN_SCALARS = {"value", "qriter", "qrerr"}

TYPES = {"LIS_INT": "INTEGER(LIS_INT)", "LIS_UNSIGNED_INT": "INTEGER(LIS_INT)",
         "LIS_REAL": "REAL(LIS_REAL)", "LIS_SCALAR": "LIS_SCALAR_TYPE",
         "LIS_Comm": "INTEGER(LIS_COMM)", "double": "REAL(C_DOUBLE)",
         "int": "INTEGER(C_INT)", "size_t": "INTEGER(C_SIZE_T)",
         "int32_t": "INTEGER(C_INT32_T)", "uint32_t": "INTEGER(C_INT32_T)",
         "int64_t": "INTEGER(C_INT64_T)", "uint64_t": "INTEGER(C_INT64_T)"}


def strip(text):
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def wrap(line, indent):
    """Break a line at ', ' so that it fits 80 columns."""
    out = []
    while len(line) > 78:
        cut = line.rfind(", ", 0, 76)
        assert cut > indent, line
        out.append(line[:cut + 1] + " &")
        line = " " * indent + line[cut + 2:]
    return "\n".join(out + [line])


def parse_args(fn, text):
    """-> list of (name, type, kind) with kind value | intent | intent(*)"""
    args = []
    if text.strip() in ("", "void"):
        return args
    for raw in text.split(","):
        m = re.fullmatch(r"\s*(const\s+)?(\w+)\s*(\**)\s*(\w+)\s*(\[\d*\])?\s*",
                         raw)
        assert m, (fn, raw)
        const, ctype, stars, name, br = m.groups()
        key = (fn, name)
        depth = len(stars) + bool(br)
        listed = lambda names: name in names or key in names
        opt = ", OPTIONAL" if listed(OPTIONAL) else ""
        if ctype in callbacks:
            assert depth == 0
            args.append((name, "TYPE(C_FUNPTR), VALUE", ""))
        elif ctype == "void":
            args.append((name, "TYPE(C_PTR), " +
                         ("VALUE" if depth == 1 else "INTENT(OUT)"), ""))
        elif ctype == "char":
            out = re.search(r"get_\w+name$", fn)
            args.append((name, "CHARACTER(1, C_CHAR), INTENT(" +
                         ("INOUT" if out else "IN") + ")", "(*)"))
        elif depth == 2 or fn in BORROWED + [
                "lis_matrix_set_csr", "lis_matrix_set_csr_external",
                "lis_matrix_set_csr_values_external",
                "lis_vector_set_external"] and depth:
            # raw addresses; the wrapper deals with the ownership
            args.append((name, "TYPE(C_PTR), " +
                         ("VALUE" if depth == 1 else "INTENT(OUT)"), ""))
        elif depth == 0:
            args.append((name, TYPES[ctype] + ", VALUE", ""))
        elif const and ctype in STRUCTS and name != "stages":
            args.append((name, TYPES[ctype] + opt + ", INTENT(IN)", ""))
        elif (br or const or listed(ARRAYS) or
              fn.startswith("lis_array_") and name not in ARRAY_FN_SCALARS):
            read = (const or ctype in HANDLES or "_scatter" in fn
                    or name == "index" or re.search(r"_set_|_malloc", fn))
            args.append((name, TYPES[ctype] + opt + ", INTENT(" +
                         ("IN" if read else "INOUT") + ")", "(*)"))
        else:
            args.append((name, TYPES[ctype] + opt + ", INTENT(" +
                         ("INOUT" if key in INOUT else "OUT") + ")", ""))
    names = [a[0].lower() for a in args]
    assert len(set(names)) == len(names), (fn, names)
    return args


def interface(ret, fn, args, fname):
    kind = "SUBROUTINE" if ret == "void" else "FUNCTION"
    head = f"  {kind} {fname}({', '.join(a[0] for a in args)})"
    out = [wrap(head, 6) + " &",
           "    " + ("" if ret == "void" else "RESULT(ans) ") +
           f'BIND(C, NAME="{fn}")', "    IMPORT"]
    out += [f"    {t} :: {n}{dim}" for n, t, dim in args]
    if ret != "void":
        out.append(f"    {TYPES[ret]} :: ans")
    return "\n".join(out + [f"  END {kind} {fname}"])


def string_wrapper(fn, args):
    out = [wrap(f"FUNCTION {fn}({', '.join(a[0] for a in args)})", 4)
           + " RESULT(ans)"]
    call = []
    for n, t, dim in args:
        if t.startswith("CHARACTER"):
            out.append(f"  CHARACTER(*), INTENT(IN) :: {n}")
            call.append(f"TRIM({n})//C_NULL_CHAR")
        else:
            out.append(f"  {t.replace(', VALUE', ', INTENT(IN)')} :: {n}{dim}")
            call.append(n)
    out += ["  INTEGER(LIS_INT) :: ans",
            wrap(f"  ans = c_{fn}({', '.join(call)})", 6),
            f"END FUNCTION {fn}", ""]
    return "\n".join(out)


def borrowed_wrapper(fn, args):
    out = [wrap(f"FUNCTION {fn}({', '.join(a[0] for a in args)})", 4)
           + " RESULT(ierr)"]
    call = []
    for n, t, _ in args:
        if t.startswith("TYPE(C_PTR)"):
            ftype, loc = (("LIS_SCALAR_TYPE", "sloc") if n == "value"
                          else ("INTEGER(LIS_INT)", "iloc"))
            out.append(f"  {ftype}, TARGET, INTENT(INOUT) :: {n}(:)")
            call.append(f"{loc}({n})")
        else:
            out.append(f"  {t.replace(', VALUE', ', INTENT(IN)')} :: {n}")
            call.append(n)
    out += ["  INTEGER(LIS_INT) :: ierr",
            wrap(f"  ierr = borrow(A, c_{fn}({', '.join(call)}))", 6),
            f"END FUNCTION {fn}", ""]
    return "\n".join(out)


def constants(texts):
    vals, out = {}, []
    for text in texts:
        for name, expr in re.findall(
                r"^[ \t]*#define[ \t]+(LIS_\w+)[ \t]+([^\n]+?)[ \t]*$",
                text, re.M):
            expr = re.sub(r"\b(\d+)[uU]\b", r"\1", expr)
            if not re.fullmatch(r"[\w\s+()-]+", expr):
                continue
            try:
                val = eval(expr, {}, vals)
            except (NameError, SyntaxError):
                continue        # types, strings, macros
            if vals.setdefault(name, val) != val:
                raise SystemExit(f"{name} has two values")
            line = f"INTEGER(LIS_INT), PARAMETER, PUBLIC :: {name} = {val}"
            if len(line) > 78:
                line = line.replace(":: ", "::&\n  & ")
            if line not in out:
                out.append(line)
    return vals, "\n".join(out)


def find_types(text, used):
    """Handles and structs that the bound functions need."""
    handles = [n for n in re.findall(
        r"typedef\s+struct\s+\w+\s*\*\s*(\w+)\s*;", text) if n in used]
    bodies = {}
    for body, name in re.findall(
            r"typedef\s+struct\s*\w*\s*\{([^{}]*)\}\s*(\w+)\s*;", text):
        bodies[name] = body
    need = [n for n in bodies if n in used]
    for name in need:       # nested structs; need grows
        need += [t for t in re.findall(r"\w+", bodies[name])
                 if t in bodies and t not in need]
    order = []              # a struct comes after the ones it contains
    while len(order) < len(need):
        order += [n for n in need if n not in order and
                  all(t in order or t not in bodies
                      for t in re.findall(r"\w+", bodies[n]))]
    return handles, {n: bodies[n] for n in order}


def structs(bodies, consts):
    out = []
    for name, body in bodies.items():
        out.append(f"TYPE, BIND(C), PUBLIC :: {name}")
        for decl in body.split(";"):
            if not decl.strip():
                continue
            const, ctype, rest = re.fullmatch(
                r"\s*(const\s+)?(\w+)\b(.*)", decl, re.S).groups()
            for item in rest.split(","):
                star, field, dim = re.fullmatch(
                    r"\s*(\*?)\s*(\w+)\s*(?:\[(\w+)\])?\s*", item).groups()
                if star:
                    ftype, init = "TYPE(C_PTR)", " = C_NULL_PTR"
                elif ctype in bodies:
                    ftype, init = f"TYPE({ctype})", ""
                elif field == "version" and name + "_VERSION" in consts:
                    ftype, init = TYPES[ctype], f" = {consts[name + '_VERSION']}"
                elif ctype == "char":
                    ftype, init = "CHARACTER(1, C_CHAR)", " = C_NULL_CHAR"
                else:
                    ftype, init = TYPES[ctype], " = 0"
                out.append(f"  {ftype} :: {field}" +
                           (f"({dim})" if dim else "") + init)
        out += [f"END TYPE {name}", ""]
    return "\n".join(out).rstrip()


def main():
    global callbacks, HANDLES, STRUCTS
    texts = [strip((INC / h).read_text()) for h in HEADERS]
    everything = "\n".join(texts)
    callbacks = set(re.findall(r"typedef\s+\w+\s*\(\s*\*\s*(\w+)\s*\)",
                               everything))

    protos = {}
    pat = r"\b(LIS_INT|void|double)\s+((?:lis_|CHKERR)\w*)\s*\(([^()]*)\)\s*;"
    sources = [(t, None) for t in texts + [SHIMS]]
    sources += [(strip((INC / h).read_text()), names)
                for h, names in INTERNAL.items()]
    for text, only in sources:
        for ret, fn, args in re.findall(pat, text):
            if SKIP.match(fn) or (only is not None and fn not in only):
                continue
            protos[fn] = (ret, args)
    used = set(re.findall(r"\w+", " ".join(a for _, a in protos.values())))
    HANDLES, STRUCTS = find_types(everything, used)
    TYPES.update({n: f"TYPE({n})" for n in HANDLES + list(STRUCTS)})
    protos = {fn: (ret, parse_args(fn, args))
              for fn, (ret, args) in protos.items()}
    missing = [n for n in WRAPPED + BORROWED + sum(INTERNAL.values(), [])
               if n not in protos]
    assert not missing, missing

    vals, const = constants(texts)
    clash = ({v.lower() for v in vals} &
             {n.lower() for n in list(protos) + HANDLES + list(STRUCTS)})
    assert not clash, clash

    ifaces, public, strings, borrowed = [], [], [], []
    for fn, (ret, args) in protos.items():
        is_string = (fn not in WRAPPED and
                     any(t.startswith("CHARACTER") for _, t, _ in args))
        private = fn in WRAPPED or fn in BORROWED or is_string
        ifaces.append(interface(ret, fn, args, ("c_" if private else "") + fn))
        if is_string:
            strings.append(string_wrapper(fn, args))
        if fn in BORROWED:
            borrowed.append(borrowed_wrapper(fn, args))
        if (not private or is_string) and not fn.startswith("lis_fc_"):
            public.append(f"PUBLIC :: {fn}")

    handles = "\n\n".join(
        f"TYPE, BIND(C), PUBLIC :: {n}\n  PRIVATE\n"
        f"  TYPE(C_PTR) :: ptr = C_NULL_PTR\nEND TYPE {n}" for n in HANDLES)
    parts = {"CONSTANTS": const, "HANDLES": handles,
             "STRUCTS": structs(STRUCTS, vals),
             "INTERFACES": "\n".join(public) + "\n\nINTERFACE\n" +
             "\n\n".join(ifaces) + "\nEND INTERFACE",
             "BORROWED": "\n".join(borrowed).rstrip(),
             "STRINGS": "\n".join(strings).rstrip()}
    text = (HERE / "lis_module.F90.in").read_text()
    for key, val in parts.items():
        assert text.count(f"!@{key}@") == 1, key
        text = text.replace(f"!@{key}@", val)
    text = ("! Generated by gen_lis_module.py from lis_module.F90.in and the "
            "C headers.\n! Edit those files, not this one.\n\n" + text)

    target = HERE / "lis_module.F90"
    if "--check" in sys.argv:
        if not target.exists() or target.read_text() != text:
            sys.exit("lis_module.F90 is stale: run gen_lis_module.py")
        return
    target.write_text(text)
    print(f"{len(protos)} bindings, {len(vals)} constants")


if __name__ == "__main__":
    main()
