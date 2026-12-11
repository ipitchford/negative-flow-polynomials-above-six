"""Cross-check the exact forward integer, independent enclosure and derivative budget."""
from pathlib import Path
import sys
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(20000)
def get(name, key):
    lines = Path(name).read_text().splitlines()
    vals = [s.split()[-1] for s in lines if s.startswith(key + ' ')]
    assert len(vals)==1
    return int(vals[0])
x=get('forward.log','value')
v=get('certificate.log','value')
err=get('certificate.log','error')
def check_error(bound, shift, rounds):
    error = 0
    for _ in range(rounds):
        error = ((bound*error)>>shift)+2
    return error
assert err==check_error(22500,14,1900)
assert x<0 and v+err<0
assert 118*(1<<1118) < (-v-err)*100 < 120*(1<<1118)
unit=1<<(14*1900-1200)
assert abs(x-v*unit)<=err*unit
assert -x>10**4136*100**1923
bound=1923*225**1900*8**23
for odd in range(1,46,2):
    bound*=odd
assert bound<10**4522
print('Exact numerator bit length', x.bit_length())
print('Backward distance bits', abs(x-v*unit).bit_length(), 'allowance bits', (err*unit).bit_length())
print('The exact result lies in the backward interval.')
print('Negative sum magnitude > 10^4136, derivative bound < 10^4522, radius 10^-400 verified.')
back=get('flow_605.log','value')
eb=get('flow_605.log','error')
fwd=get('forward2.log','value')
ef=get('forward2.log','absolute error at most')
assert eb==check_error(4700,12,2600)
assert back+eb < -(1<<600) and fwd+ef < 0
assert abs((back<<250)-fwd) <= (eb<<250)+ef
assert (1<<(600+12*2600-1550))>10**5692*20**2624
bound=2624*235**2600*8**24
for odd in range(1,48,2):
    bound*=odd
assert bound<10**6220
print('6.05 independent enclosures overlap. Both negative. Derivative and radius 10^-530 verified.')
y=get('exact2.log','value')
assert y<0 and abs(y-(back<<(12*2600-1550)))<=eb<<(12*2600-1550)
assert abs(y-(fwd<<(12*2600-1800)))<=ef<<(12*2600-1800)
print('6.05 exact result lies in both enclosures. Numerator bits', y.bit_length())
