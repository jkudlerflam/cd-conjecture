"""Verify both identities as polynomial rows on the eight local occupation amplitudes."""
import sympy as sp

c, d, q, r = sp.symbols("c d q r")
z, x, y, xy, w, xw, yw, xyw = sp.symbols("z x y xy w xw yw xyw")
s, u = c+d, c*d-q
left = xy+r*c*(x-y)+r**2*q*z
right = yw+r*d*(y-w)+r**2*q*z
left_w = xyw+r*c*(xw-yw)+r**2*q*w
right_x = xyw+r*d*(xy-xw)+r**2*q*x
long = s*(xw+r**2*q*z)+r*u*(x-w)
long_y = s*(xyw+r**2*q*y)+r*u*(xy-yw)
assert sp.expand(left_w+r*d*left-right_x+r*c*right-r*long) == 0
assert sp.expand(s*left_w+r*(c*c+q)*right+r*u*left-r*c*long-long_y) == 0
print("Vacant and occupied middle rows passed")
