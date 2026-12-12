/* Command line verifier for version 1 sorted certificate streams. */
#include "rational.h"
#include "sha256.h"

enum { MAX_LINE = 65536, MAX_RECORDS = 100000 };
static char line[MAX_LINE + 1], previous[MAX_LINE + 1];
static const char *cursor;
static bool have_key;

static void read_line(FILE *in, Sha256 *sha) {
    line_no++;
    int c;
    size_t n = 0;
    while ((c = fgetc(in)) != '\n') {
        require(c >= ' ' && c <= '~' && n < MAX_LINE, "expected printable ASCII line");
        line[n++] = (char)c;
        sha_byte(sha, (uint8_t)c);
    }
    sha_byte(sha, '\n');
    line[n] = 0;
    cursor = line;
    have_key = false;
}

static bool digit(char c) { return '0' <= c && c <= '9'; }

static I natural(void) {
    require(digit(*cursor), "missing decimal digits");
    if (*cursor == '0') require(!digit(cursor[1]), "leading zero");
    I x = 0;
    do {
        x = checked_add(checked_mul(x, 10), *cursor - '0');
        cursor++;
    } while (digit(*cursor));
    return x;
}

static Q take(void) {
    require(*cursor == ' ', "expected single separator");
    cursor++;
    bool minus = *cursor == '-';
    if (minus) cursor++;
    I a = natural(), b = 1;
    require(!minus || a != 0, "negative zero");
    if (*cursor == '/') {
        cursor++;
        b = natural();
        require(b > 1 && gcd128(a, b) == 1, "unreduced fraction");
    }
    return (Q){minus ? -a : a, b};
}

static int take_int(int lo, int hi) {
    Q x = take();
    require(x.d == 1 && x.n >= lo && x.n <= hi, "expected bounded integer");
    return (int)x.n;
}

static void emit(Q expected) {
    if (!have_key) {
        size_t length = (size_t)(cursor - line);
        char next = line[length];
        line[length] = 0;
        require(strcmp(previous, line) < 0, "duplicate or unordered input");
        memcpy(previous, line, length + 1);
        line[length] = next;
        have_key = true;
    }
    require(eq(take(), expected), "certificate mismatch");
}

static void emit_int(int x) { emit(qi(x)); }

#include "bloch.h"
#include "elastic.h"
#include "frames.h"
#include "ssh.h"

static void record(void) {
    char tag[16];
    size_t n = strcspn(cursor, " ");
    require(n && n < sizeof tag, "invalid tag");
    memcpy(tag, cursor, n);
    tag[n] = 0;
    cursor += n;
    if (!strcmp(tag, "chain") || !strcmp(tag, "gap") || !strcmp(tag, "layers"))
        bloch_record(tag);
    else if (!strcmp(tag, "ssh") || !strcmp(tag, "wall"))
        ssh_record(tag);
    else if (!strcmp(tag, "frame"))
        frame_record(tag);
    else if (!strcmp(tag, "hinge") || !strcmp(tag, "stable") || !strcmp(tag, "mixture"))
        elastic_record(tag);
    else require(false, "unknown tag");
    require(have_key && *cursor == 0, "wrong witness length");
}

int main(int argc, char **argv) {
    require(argc == 2, "usage: verify FILE");
    FILE *in = fopen(argv[1], "rb");
    require(in != NULL, "cannot open certificates");
    Sha256 sha = sha_start();
    read_line(in, &sha);
    require(strncmp(cursor, "certs 1 ", 8) == 0, "invalid header");
    cursor += 7;
    int count = take_int(1, MAX_RECORDS);
    require(!*cursor, "invalid count");
    for (int i = 0; i < count; i++) {
        read_line(in, &sha);
        record();
    }
    require(fgetc(in) == EOF && !ferror(in), "extra bytes or read error");
    require(fclose(in) == 0, "close error");
    sha_print(&sha);
    return fflush(stdout) || ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
