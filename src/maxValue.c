#include <stdlib.h>
#include "maxValue.h"

int maxValue(const int arr[], const int size)
{
    size_t i;
    int max_val = arr[0];

    for (i = 1; i < size; ++i)
    {
        if (arr[i] > max_val)
        {
            max_val = arr[i];
        }
    }
    return max_val;
}