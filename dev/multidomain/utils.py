import numpy as np
# from numba import njit
#
#
# @njit(cache=True)
def res_trid(ai, bi, ci, ui, dms):
    a = ai.copy()
    b = bi.copy()
    c = ci.copy()
    u = ui.copy()
    a[dms-2] = c[dms-2]/b[dms-1]
    u[dms-1] = u[dms-1]/b[dms-1]
    ks = np.arange(dms-2, 0, -1)
    for k in ks:
        b[k] = b[k] - c[k]*a[k]
        a[k-1] = a[k-1]/b[k]
        u[k] = (u[k]-c[k]*u[k+1])/b[k]

    b[0] = b[0]-c[0]*a[0]
    u[0] = (u[0]-c[0]*u[1])/b[0]

    for k in range(1, dms):
        u[k] = u[k]-a[k-1]*u[k-1]
    return u


# @njit(cache=True)
def mul_trid(a, b, c, u, dms):
    temp = np.zeros((dms), dtype=np.cdouble)
    temp[0] = b[0]*u[0] + c[0]*u[1]
    temp[1:dms-1] = a[0:dms-2] * u[0:dms-2] + \
        b[1:dms-1] * u[1:dms-1] + c[1:dms-1] * u[2:dms]
    temp[dms-1] = a[dms-2] * u[dms-2] + b[dms-1] * u[dms-1]
    return temp

