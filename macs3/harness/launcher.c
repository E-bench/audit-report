
/* Body of the launcher (build.sh writes the module table, the search path and the script's path in front of it).
 * Runs MACS3's `macs3` script (or, with --dfz-script, another Python file) in an embedded CPython with the extension
 * modules as built-in modules. */
#include <sched.h>
#include <stdlib.h>
#include <string.h>

static void fail(PyStatus st, PyConfig *c) {
    PyConfig_Clear(c);
    Py_ExitStatusException(st);
}

int main(int argc, char **argv) {
    int first = 1;
    /* --dfz-cpus <n>: keep the first n CPUs of the affinity mask (the harness's option, not MACS3's) */
    if (argc > 2 && !strcmp(argv[1], "--dfz-cpus")) {
        int n = atoi(argv[2]), k = 0;
        cpu_set_t have, keep;
        CPU_ZERO(&keep);
        if (n > 0 && sched_getaffinity(0, sizeof have, &have) == 0) {
            for (int i = 0; i < CPU_SETSIZE && k < n; i++)
                if (CPU_ISSET(i, &have)) { CPU_SET(i, &keep); k++; }
            sched_setaffinity(0, sizeof keep, &keep);
        }
        first = 3;
    }
    /* --dfz-script <file.py> [args]: run that Python file in place of the macs3 script, with the same modules (for
     * checks of MACS3's Python API on the same builds) */
    const char *script = SCRIPT;
    if (argc > first + 1 && !strcmp(argv[first], "--dfz-script")) {
        script = argv[first + 1];
        first += 2;
    }
    for (int i = 0; MODS[i].name; i++)
        if (PyImport_AppendInittab(MODS[i].name, MODS[i].init) < 0) return 120;
    PyConfig c;
    PyConfig_InitIsolatedConfig(&c);
    PyStatus st;
    c.safe_path = 1;
    c.use_hash_seed = 1;   /* PYTHONHASHSEED=0: set and dict order of strings is the same in every run */
    c.hash_seed = 0;
    c.parse_argv = 0;
    st = PyConfig_SetBytesString(&c, &c.program_name, EXE);
    if (PyStatus_Exception(st)) fail(st, &c);
    st = PyConfig_SetBytesString(&c, &c.executable, EXE);   /* sys.executable */
    if (PyStatus_Exception(st)) fail(st, &c);
    st = PyConfig_SetBytesString(&c, &c.run_filename, script);
    if (PyStatus_Exception(st)) fail(st, &c);
    c.module_search_paths_set = 1;
    for (int i = 0; PATHS[i]; i++) {
        wchar_t *w = Py_DecodeLocale(PATHS[i], NULL);
        if (!w) return 121;
        st = PyWideStringList_Append(&c.module_search_paths, w);
        PyMem_RawFree(w);
        if (PyStatus_Exception(st)) fail(st, &c);
    }
    char **av = malloc(sizeof(char *) * (size_t)(argc - first + 2));
    int an = 0;
    av[an++] = script == SCRIPT ? "macs3" : (char *)script;
    for (int i = first; i < argc; i++) av[an++] = argv[i];
    av[an] = NULL;
    st = PyConfig_SetBytesArgv(&c, an, av);
    if (PyStatus_Exception(st)) fail(st, &c);
    st = Py_InitializeFromConfig(&c);
    if (PyStatus_Exception(st)) fail(st, &c);
    PyConfig_Clear(&c);
    return Py_RunMain();
}
