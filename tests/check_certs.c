/* Standalone bounded arithmetic and matrix tests for sanitizer builds. */
#include "cert.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define COUNT(a) (sizeof(a) / sizeof((a)[0]))
#define CHECK(expr) do { \
    if (!(expr)) { \
        fprintf(stderr, "certificate check failed at line %d: %s\n", __LINE__, #expr); \
        return 1; \
    } \
} while (0)

struct example {
    const char *kind;
    size_t length;
    size_t forged_index;
    const char *forgery;
    size_t overflow_index;
    const char *fields[18];
};

static const struct example cases[] = {
    {"conic", 18, 13, "3/4", 1,
     {"1", "1", "0", "0", "0", "1/2", "0", "1", "0", "0", "1/2",
      "-7/8", "4/7", "-3/4", "0", "0", "9/16", "elliptic"}},
    {"conic", 18, 12, "1", 1,
     {"2", "1", "0", "0", "0", "2", "0", "1", "0", "0", "2",
      "0", "-", "2", "0", "0", "1", "parabolic"}},
    {"conic", 18, 16, "1", 1,
     {"1", "1", "0", "0", "0", "2", "0", "1", "0", "0", "2",
      "1", "-", "3", "0", "0", "9", "hyperbolic"}},
    {"cr3bp", 12, 6, "-147/200", 2,
     {"1/100", "L4", "49/100", "1/2", "29901/10000", "3/4", "147/200",
      "9/4", "1", "2673/40000", "7327/10000", "stable"}},
    {"cr3bp", 12, 11, "stable", 2,
     {"1/10", "L5", "2/5", "-1/2", "291/100", "3/4", "-3/5",
      "9/4", "1", "243/400", "-143/100", "unstable"}},
    {"third_law", 5, 4, "8", 1, {"2", "1", "2", "1/2", "4"}},
    /* Transfer between 1 and 49 has exact combined impulse 18/35.
     * Transfer between 1 and 2 needs nontrivial root brackets. */
    {"hohmann", 10, 8, "1/4", 1,
     {"1", "1", "49", "25", "1", "49/25", "1/49", "1/1225",
      "324/1225", "324/1225"}},
    {"hohmann", 10, 9, "22241844769/274877906944", 1,
     {"1", "1", "2", "3/2", "1", "4/3", "1/2", "1/3",
      "22241844769/274877906944", "88969168729/1099511627776"}},
    {"drift", 9, 7, "1", 0, {"1", "1", "1", "2", "2", "1", "3/4", "13/16", "1"}}
};

static int examples(void)
{
    const char *bad[] = {NULL, "", "01", "-0", "1/0", "1/1", "2/2", "1/-1",
                         "0/2", "1.0", "1/", "+1", "1 ", "9223372036854775808",
                         "-9223372036854775808", "1/9223372036854775808"};
    for (size_t i = 0; i < COUNT(cases); ++i) {
        struct example e = cases[i];
        CHECK(check_certificate(e.kind, e.length, e.fields) == 1);
        CHECK(!check_certificate(e.kind, e.length - 1, e.fields));
        CHECK(!check_certificate(e.kind, SIZE_MAX, e.fields));
        e.fields[e.forged_index] = e.forgery;
        CHECK(!check_certificate(e.kind, e.length, e.fields));
        e = cases[i];
        e.fields[e.overflow_index] = "9223372036854775807";
        CHECK(!check_certificate(e.kind, e.length, e.fields));
        e = cases[i];
        for (size_t j = 0; j < COUNT(bad); ++j) {
            e.fields[0] = bad[j];
            CHECK(!check_certificate(e.kind, e.length, e.fields));
        }
    }
    CHECK(!check_certificate(NULL, 18, cases[0].fields));
    CHECK(!check_certificate("conic", 18, NULL));
    CHECK(!check_certificate("unknown", 18, cases[0].fields));
    /* Even a valid period pair must fail closed when the cross product
     * exceeds the native arithmetic bound. */
    const char *large[] = {"1", "10000", "20000", "1000000000000", "8000000000000"};
    CHECK(!check_certificate("third_law", COUNT(large), large));
    return 0;
}

static int forms(void)
{
    const char *rational[] = {"1/2", "1", "-3/4", "1/2"};
    CHECK(check_form(2, 1, 4, rational) == 1);
    CHECK(!check_form(2, 1, 3, rational));
    CHECK(!check_form(2, 1, 4, NULL));
    CHECK(!check_form(2, 2, 4, rational));
    CHECK(!check_form(0, 1, 4, rational));
    rational[0] = "1/3";
    CHECK(!check_form(2, 1, 4, rational));

    /* det [[3,u],[u^2,1]] = 3 - u^3 = 1. */
    const char *cubic[] = {"3", "0", "0", "0", "1", "0",
                           "0", "0", "1", "1", "0", "0"};
    CHECK(check_form(2, 3, COUNT(cubic), cubic) == 1);
    cubic[7] = "1";
    CHECK(!check_form(2, 3, COUNT(cubic), cubic));
    cubic[7] = NULL;
    CHECK(!check_form(2, 3, COUNT(cubic), cubic));

    const char *shear[] = {"1", "1/1000000007", "0", "1"};
    CHECK(check_form(2, 1, 4, shear) == 1);  /* first prime divides denominator */
    shear[1] = "0";
    shear[3] = "1000000008";  /* passes modulo first prime alone */
    CHECK(!check_form(2, 1, 4, shear));
    shear[3] = "1";
    const char *bad[] = {"1/0", "1/", "-0", "00", "1/01", " 1", "1.0", NULL};
    for (size_t i = 0; i < COUNT(bad); ++i) {
        shear[1] = bad[i];
        CHECK(!check_form(2, 1, 4, shear));
    }
    char huge[1026];
    memset(huge, '9', sizeof(huge) - 1);
    huge[sizeof(huge) - 1] = '\0';
    shear[1] = huge;
    CHECK(!check_form(2, 1, 4, shear));
    ++shear[1];
    CHECK(check_form(2, 1, 4, shear) == 1);

    const char *diag[36];
    for (size_t i = 0; i < COUNT(diag); ++i)
        diag[i] = i % 7 == 0 ? "1" : "0";
    diag[0] = "2";
    diag[21] = "1/2";
    CHECK(check_form(6, 1, COUNT(diag), diag) == 1);
    diag[21] = "1";
    diag[7] = "1/2";  /* determinant one, wrong conjugate pair */
    CHECK(!check_form(6, 1, COUNT(diag), diag));
    return 0;
}

int main(void)
{
    CHECK(examples() == 0);
    CHECK(forms() == 0);
    puts("certificate self-test passed");
    return 0;
}
