#ifndef pento_c_min
#define pento_c_min

#define min(a, b) ({ __typeof__(a) _a = (a); __typeof__(b) _b = (b);_a < _b ? _a : _b; });

#endif