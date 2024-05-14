#include <stdlib.h>
#include "maxValue.h"

int maxValue(const int arr[], const size_t size)
{
    int max_val = arr[0];

    for (size_t i = 1; i < size; ++i)
    {
        if (arr[i] > max_val)
        {
            max_val = arr[i];
        }
    }
    return max_val;
}