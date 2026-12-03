#include <stdio.h>
#include <math.h>

int lpc_uv_value_old(const double *uv, size_t half, double omega, double *result)
{
    if(!uv || !result || half == 0 || !isfinite(omega))return 1;

    double value = uv[half];

    for(size_t i = 1; i <= half; i++)
    {
        value += 2.0 * uv[half - i] * cos((double)i * omega);
    }

    if(!isfinite(value))return 1;

    *result = value;
    return 0;
}

int lpc_uv_value(const double *uv, size_t half, double omega, double *result)
{
    if(!uv || !result || half == 0 || !isfinite(omega))return 1;

    double value = uv[half];
    double prev=1.0,c = cos(omega),now = c;
    for(size_t i = 1; i <= half; i++)
    {
        value += 2.0 * uv[half - i] * now;
        double temp = 2 * c * now - prev;
        prev = now;
        now = temp;
    }

    if(!isfinite(value))return 1;

    *result = value;
    return 0;
}

int main()
{

    double arr[26];
    for(int i=0;i<26;i++)
    {
        arr[i] = sin(i+1.0)/(i+1.0);
    }
    double omega[9]={0.001, 0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.14};
    double result1,result2;
    for(int i=0;i<9;i++)
    {
        if(!lpc_uv_value(arr,2,omega[i],&result1))
        {
            if(!lpc_uv_value_old(arr,2,omega[i],&result2))
            printf("%.3e\n",fabs(result1-result2));
            printf("res1 = %e res2 = %e\n",result1,result2);
        }
    }
    return 0;
}