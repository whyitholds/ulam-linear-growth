
### L = 2000: per set (window (2^21, 2^22]) 

| set | stored dose-table row (class, line, strength, locked<=1e-5) | sequence, same reader (class, theta, strength) | takes theta0 | recursion (class, level d2, theta, strength) | takes theta0 |
|---|---|---|---|---|---|
| t0.2718_a0.15_b1 | CURVE, 0.401314, 0.079, no | CURVE, 0.000414, 0.106 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.15_b2 | CURVE, 0.138067, 0.078, no | CURVE, 0.000401, 0.114 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.15_b3 | FLAT, 0.001327, 0.399, no | FLAT, 0.000442, 0.888 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.20_b1 | CURVE, 0.138414, 0.083, no | CURVE, 0.138414, 0.081 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.20_b2 | CURVE, 0.299782, 0.072, no | CURVE, 0.000435, 0.118 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.20_b3 | CURVE, 0.160152, 0.075, no | CURVE, 0.160152, 0.075 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.30_b1 | FLAT, 0.271800, 0.890, LOCK | FLAT, 0.271801, 0.887 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.30_b2 | FLAT, 0.271813, 0.889, no | FLAT, 0.271813, 0.869 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.30_b3 | FLAT, 0.271793, 0.894, LOCK | FLAT, 0.271793, 0.883 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.2718_a0.45_b1 | FLAT, 0.271819, 0.893, no | FLAT, 0.271819, 0.874 | TAKES | FLAT, 7.23e-03, 0.271817, 0.889 | TAKES |
| t0.2718_a0.45_b2 | FLAT, 0.271793, 0.904, LOCK | FLAT, 0.271793, 0.903 | TAKES | FLAT, 7.79e-03, 0.271808, 0.894 | TAKES |
| t0.2718_a0.45_b3 | FLAT, 0.271782, 0.898, no | FLAT, 0.271782, 0.898 | TAKES | FLAT, 7.14e-03, 0.271824, 0.891 | TAKES |
| t0.3819_a0.15_b1 | FLAT, 0.381901, 0.898, LOCK | FLAT, 0.381901, 0.896 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.15_b2 | CURVE, 0.016008, 0.075, no | CURVE, 0.000449, 0.080 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.15_b3 | FLAT, 0.001858, 0.613, no | FLAT, 0.000929, 0.887 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.20_b1 | FLAT, 0.381913, 0.888, no | FLAT, 0.381913, 0.887 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.20_b2 | FLAT, 0.381869, 0.861, no | FLAT, 0.381869, 0.851 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.20_b3 | FLAT, 0.001850, 0.616, no | FLAT, 0.000925, 0.867 | no | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.30_b1 | FLAT, 0.381914, 0.898, no | FLAT, 0.381914, 0.898 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.30_b2 | FLAT, 0.381891, 0.887, LOCK | FLAT, 0.381891, 0.886 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.30_b3 | FLAT, 0.381900, 0.886, LOCK | FLAT, 0.381900, 0.875 | TAKES | CURVE, 1.40e-03, 0.000004, 0.038 | no |
| t0.3819_a0.45_b1 | FLAT, 0.381934, 0.914, no | FLAT, 0.381934, 0.914 | TAKES | FLAT, 7.87e-03, 0.381898, 0.898 | TAKES |
| t0.3819_a0.45_b2 | FLAT, 0.381904, 0.905, LOCK | FLAT, 0.381904, 0.905 | TAKES | FLAT, 7.22e-03, 0.381904, 0.898 | TAKES |
| t0.3819_a0.45_b3 | FLAT, 0.381919, 0.889, no | FLAT, 0.381919, 0.886 | TAKES | FLAT, 7.50e-03, 0.381904, 0.881 | TAKES |

### L = 2000: counts by a (sets per cell, both theta0)

| a | sets | sequence levels (FLAT) | sequence takes theta0 (3.5e-5, 3x ctl) | stored table: locked (1e-5) | recursion levels (FLAT) | recursion follows curve | recursion takes theta0 | same fate | sequence FLAT but recursion CURVE |
|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 6 | 3 | 1 | 1 | 0 | 6 | 0 | 3 | 3 |
| 0.2 | 6 | 3 | 2 | 0 | 0 | 6 | 0 | 3 | 3 |
| 0.3 | 6 | 6 | 6 | 4 | 0 | 6 | 0 | 0 | 6 |
| 0.45 | 6 | 6 | 6 | 2 | 6 | 0 | 6 | 6 | 0 |

### L = 500: per set (window (2^21, 2^22]) 

| set | stored dose-table row (class, line, strength, locked<=1e-5) | sequence, same reader (class, theta, strength) | takes theta0 | recursion (class, level d2, theta, strength) | takes theta0 |
|---|---|---|---|---|---|
| t0.2718_a0.15_b1 | FLAT, 0.003703, 0.884, no | FLAT, 0.003703, 0.882 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.2718_a0.15_b2 | FLAT, 0.490600, 0.896, no | FLAT, 0.490600, 0.878 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.2718_a0.15_b3 | FLAT, 0.271976, 0.879, no | FLAT, 0.271976, 0.879 | no | FLAT, 9.91e-03, 0.001623, 0.887 | no |
| t0.2718_a0.20_b1 | FLAT, 0.001695, 0.906, no | FLAT, 0.001695, 0.905 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.2718_a0.20_b2 | FLAT, 0.348162, 0.858, no | FLAT, 0.348162, 0.842 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.2718_a0.20_b3 | FLAT, 0.017531, 0.863, no | FLAT, 0.017531, 0.849 | no | FLAT, 9.10e-03, 0.001634, 0.900 | no |
| t0.2718_a0.30_b1 | FLAT, 0.272382, 0.899, no | FLAT, 0.272382, 0.899 | no | FLAT, 9.76e-03, 0.001637, 0.899 | no |
| t0.2718_a0.30_b2 | FLAT, 0.271784, 0.890, no | FLAT, 0.271784, 0.883 | TAKES | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.2718_a0.30_b3 | FLAT, 0.001646, 0.839, no | FLAT, 0.001646, 0.826 | no | FLAT, 1.12e-02, 0.001638, 0.900 | no |
| t0.2718_a0.45_b1 | FLAT, 0.271976, 0.885, no | FLAT, 0.271976, 0.874 | no | FLAT, 6.40e-03, 0.001652, 0.891 | no |
| t0.2718_a0.45_b2 | FLAT, 0.271650, 0.904, no | FLAT, 0.271650, 0.901 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.2718_a0.45_b3 | FLAT, 0.271862, 0.896, no | FLAT, 0.271862, 0.892 | no | FLAT, 2.13e-02, 0.271788, 0.893 | TAKES |
| t0.3819_a0.15_b1 | FLAT, 0.001646, 0.869, no | FLAT, 0.001646, 0.867 | no | FLAT, 6.91e-03, 0.001628, 0.893 | no |
| t0.3819_a0.15_b2 | FLAT, 0.111793, 0.894, no | FLAT, 0.111793, 0.892 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.3819_a0.15_b3 | FLAT, 0.001640, 0.901, no | FLAT, 0.001640, 0.884 | no | FLAT, 1.06e-02, 0.001619, 0.885 | no |
| t0.3819_a0.20_b1 | FLAT, 0.381907, 0.861, LOCK | FLAT, 0.381907, 0.861 | TAKES | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.3819_a0.20_b2 | FLAT, 0.154635, 0.832, no | FLAT, 0.154635, 0.824 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.3819_a0.20_b3 | FLAT, 0.490461, 0.831, no | FLAT, 0.490461, 0.828 | no | FLAT, 1.21e-02, 0.001612, 0.885 | no |
| t0.3819_a0.30_b1 | FLAT, 0.381859, 0.897, no | FLAT, 0.381859, 0.894 | no | FLAT, 9.36e-03, 0.001657, 0.890 | no |
| t0.3819_a0.30_b2 | FLAT, 0.381690, 0.908, no | FLAT, 0.381690, 0.900 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.3819_a0.30_b3 | FLAT, 0.381960, 0.894, no | FLAT, 0.381960, 0.894 | no | FLAT, 7.38e-03, 0.001602, 0.899 | no |
| t0.3819_a0.45_b1 | FLAT, 0.382041, 0.886, no | FLAT, 0.382041, 0.884 | no | FLAT, 1.51e-02, 0.381799, 0.852 | no |
| t0.3819_a0.45_b2 | FLAT, 0.381715, 0.910, no | FLAT, 0.381715, 0.902 | no | CURVE, 1.41e-03, 0.000004, 0.038 | no |
| t0.3819_a0.45_b3 | FLAT, 0.381884, 0.888, no | FLAT, 0.381884, 0.874 | TAKES | FLAT, 1.70e-02, 0.381834, 0.895 | no |

### L = 500: counts by a (sets per cell, both theta0)

| a | sets | sequence levels (FLAT) | sequence takes theta0 (3.5e-5, 3x ctl) | stored table: locked (1e-5) | recursion levels (FLAT) | recursion follows curve | recursion takes theta0 | same fate | sequence FLAT but recursion CURVE |
|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 6 | 6 | 0 | 0 | 3 | 3 | 0 | 3 | 3 |
| 0.2 | 6 | 6 | 1 | 1 | 2 | 4 | 0 | 2 | 4 |
| 0.3 | 6 | 6 | 1 | 0 | 4 | 2 | 0 | 4 | 2 |
| 0.45 | 6 | 6 | 1 | 0 | 4 | 2 | 1 | 4 | 2 |

### L = 8000: per set (window (2^24, 2^25]) 

| set | stored dose-table row (class, line, strength, locked<=1e-5) | sequence, same reader (class, theta, strength) | takes theta0 | recursion (class, level d2, theta, strength) | takes theta0 |
|---|---|---|---|---|---|
| t0.2718_a0.20_b1 | FLAT, 0.271809, 0.896, LOCK | FLAT, 0.271809, 0.894 | TAKES | CURVE, 5.20e-04, 0.000001, 0.038 | no |
| t0.2718_a0.20_b2 | FLAT, 0.271802, 0.897, LOCK | FLAT, 0.271802, 0.881 | TAKES | CURVE, 5.20e-04, 0.000001, 0.038 | no |
| t0.2718_a0.20_b3 | FLAT, 0.271802, 0.898, LOCK | FLAT, 0.271802, 0.898 | TAKES | CURVE, 5.20e-04, 0.000001, 0.038 | no |
| t0.2718_a0.30_b1 | FLAT, 0.271799, 0.895, LOCK | FLAT, 0.271799, 0.893 | TAKES | FLAT, 1.86e-03, 0.271800, 0.886 | TAKES |
| t0.2718_a0.30_b2 | FLAT, 0.271799, 0.892, LOCK | FLAT, 0.271799, 0.892 | TAKES | FLAT, 9.64e-04, 0.271801, 0.891 | TAKES |
| t0.2718_a0.30_b3 | FLAT, 0.271807, 0.895, LOCK | FLAT, 0.271807, 0.895 | TAKES | FLAT, 1.57e-03, 0.271801, 0.891 | TAKES |
| t0.3819_a0.20_b1 | CURVE, 0.381893, 0.576, LOCK | CURVE, 0.381893, 0.576 | TAKES | CURVE, 5.20e-04, 0.000001, 0.038 | no |
| t0.3819_a0.20_b2 | FLAT, 0.381898, 0.896, LOCK | FLAT, 0.381898, 0.892 | TAKES | CURVE, 5.20e-04, 0.000001, 0.038 | no |
| t0.3819_a0.20_b3 | FLAT, 0.381905, 0.890, LOCK | FLAT, 0.381905, 0.889 | TAKES | CURVE, 5.20e-04, 0.000001, 0.038 | no |
| t0.3819_a0.30_b1 | FLAT, 0.381906, 0.897, LOCK | FLAT, 0.381906, 0.895 | TAKES | FLAT, 1.76e-03, 0.381899, 0.893 | TAKES |

### L = 8000: counts by a (sets per cell, both theta0)

| a | sets | sequence levels (FLAT) | sequence takes theta0 (3.5e-5, 3x ctl) | stored table: locked (1e-5) | recursion levels (FLAT) | recursion follows curve | recursion takes theta0 | same fate | sequence FLAT but recursion CURVE |
|---|---|---|---|---|---|---|---|---|---|
| 0.2 | 6 | 5 | 6 | 6 | 0 | 6 | 0 | 1 | 5 |
| 0.3 | 4 | 4 | 4 | 4 | 4 | 0 | 4 | 4 | 0 |
