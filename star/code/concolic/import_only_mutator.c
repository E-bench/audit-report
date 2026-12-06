/* AFL++ custom mutator that produces no mutations: with AFL_CUSTOM_MUTATOR_ONLY=1 the afl-fuzz instance that loads it
 * never fuzzes its queue entries, it only executes (and judges) what it imports from other instance directories.
 * Used for the "importer" instance of concolic/campaign.sh, which exists to run the concolic executor's inputs through the
 * differential harness.
 *
 * Why: afl-fuzz looks at other instances only after it has finished a queue entry (afl_maybe_sync in the main loop),
 * and with a harness that takes ~80 ms per execution one entry keeps a normal instance busy for minutes; abandoning
 * the entry with SIGUSR1 does not help, an abandoned entry goes straight to the next one without the sync check.
 * With this mutator an entry is "fuzzed" in 100 ms (the pause below, which also keeps the instance from spinning),
 * so a sync request (SIGUSR2) is served at once.
 *
 *   gcc -O2 -shared -fPIC -o srf_import_only.so import_only_mutator.c
 */
#include <stddef.h>
#include <stdint.h>
#include <unistd.h>

void *afl_custom_init(void *afl, unsigned int seed) {
    (void)afl; (void)seed;
    static int token;
    return &token;
}
uint32_t afl_custom_fuzz_count(void *data, const uint8_t *buf, size_t buf_size) {
    (void)data; (void)buf; (void)buf_size;
    usleep(100000);
    return 0; /* no mutations for this queue entry */
}
size_t afl_custom_fuzz(void *data, uint8_t *buf, size_t buf_size, uint8_t **out_buf, uint8_t *add_buf, size_t add_buf_size,
                       size_t max_size) {
    (void)data; (void)buf_size; (void)add_buf; (void)add_buf_size; (void)max_size;
    *out_buf = buf;
    return 0; /* never reached (count is 0); a zero length makes afl-fuzz skip the execution */
}
void afl_custom_deinit(void *data) { (void)data; }
