# loggamma Reference Values for Testing

## SciPy Generated Reference Dataset

The following reference values were generated using Python's `scipy.special.loggamma` function with high precision:

```
x          loggamma(x)
--------   --------------------
0.001      6.90717888538385338
0.01       4.59947987804202185
0.1        2.25271265173420598
0.25       1.28802252469807743
0.5        0.57236494292469997
0.75       0.20328095143129526
0.9        0.06637623973474305
0.99       0.00585480676470995
0.999      0.00057803853289151
1.0        0.00000000000000000
1.25      -0.09827183642181311
1.5       -0.12078223763524526
1.75      -0.08440112102048569
2.0        0.00000000000000000
2.5        0.28468287047291918
2.75       0.47521466691493708
3.0        0.69314718055994529
3.25       0.93580193110872534
3.75       1.48681557859341695
4.0        1.79175946922805496
5.0        3.17805383034794575
10.0       12.80182748008146909
20.0       39.33988418719949465
50.0       144.56574394634487
100.0      359.13420536957540
```

## Special Property Values

- **At positive integers n**: ln(Γ(n)) = ln((n-1)!) 
  - ln(Γ(1)) = 0
  - ln(Γ(2)) = 0 (ln(1!))
  - ln(Γ(3)) = ln(2) ≈ 0.6931
  - ln(Γ(4)) = ln(6) ≈ 1.7918
  - ln(Γ(5)) = ln(24) ≈ 3.1781

- **At half-integers**: ln(Γ(0.5)) = ln(√π) ≈ 0.5724

- **Near unity**: The function is smooth and continuous around x = 1

- **Poles**: The function has poles at zero and negative integers (0, -1, -2, -3, ...)

## How to Generate Your Own Reference Data

Using Python:
```python
from scipy.special import loggamma
import numpy as np

# Single value
print(loggamma(2.5))  # 0.2846828704729191

# Multiple values
test_values = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
for x in test_values:
    print(f"loggamma({x}) = {loggamma(x)}")
```

## Testing Against gamma256

The reference values in `/tests/test_loggamma.rs` can be used to validate the `gamma256::gamma::gamma::loggamma` function.

Key considerations:
1. BigFloat precision is set to 640 bits (WORKING_PRECISION)
2. Tolerance should account for conversion between f64 and BigFloat representations
3. The function should correctly handle pole detection (zero and negative integers)
4. The function should produce NaN or error on invalid inputs
