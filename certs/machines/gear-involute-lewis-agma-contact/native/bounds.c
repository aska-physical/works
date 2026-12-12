#include "gear.h"

/* A failed physical predicate is data. An unsafe operand rejects the file. */
int valid_table(const int32_t *input, size_t stride, size_t n)
{
    static const int32_t bounds[FIELDS][2] = {
        [P] = {8,64}, [Q] = {8,72}, [M] = {1,4}, [C2] = {1,544},
        [B1] = {1,3072}, [B2] = {1,3456}, [A] = {1,2000}, [B] = {1,2000},
        [OS] = {1,400}, [OC] = {1,400}, [OD] = {1,400},
        [V1] = {1,512}, [V2] = {-512,-1}, [T1] = {1,25000}, [T2] = {1,28000},
        [X] = {-169,169}, [W] = {1,4096}, [WIDTH] = {1,32},
        [Y] = {1,31}, [J] = {1,31}, [K] = {16,48}, [ALLOW] = {1,1024},
        [E] = {1,640}, [H] = {1,3600}, [FORM] = {3187600,3187700},
        [SUN] = {1,128}, [RING] = {1,128}, [PLANET] = {1,128}, [NP] = {2,6},
        [WS] = {-4096,4096}, [WR] = {-4096,4096}, [WC] = {-4096,4096},
        [TS] = {-4096,4096}, [TR] = {-4096,4096}, [TC] = {-4096,4096}
    };
    for (size_t f = 0; f < FIELDS; ++f)
        for (size_t i = 0; i < n; ++i) {
            const int32_t x = input[f*stride + i];
            if (x < bounds[f][0] || x > bounds[f][1])
                return 0;
        }
    return 1;
}
