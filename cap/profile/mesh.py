from constants import *
import math
doc=json.loads(Path('proposal.json').read_text())
s=float(doc['s'][min(range(len(doc['s'])),key=lambda j:float(doc['V'][j]))])
v=min(map(float,doc['V']))
import sys
factor=float(sys.argv[1]) if len(sys.argv)>1 else 1.
a=-22000
ed=[a]
while a<82000:
    t=a/1000
    if t< -5:gap=min(1000,64*math.exp((-5-t)*.43))
    elif t< -1.5:gap=10*math.exp((-1.5-t)*.53)
    elif t< .5:gap=min(13,2.3*(v/.09)**1.6+8*abs(t-s))
    elif t< 17:gap=13*math.exp(.17*(t-.5))
    elif t< 32:gap=250
    elif t< 42:gap=500
    else:gap=1000
    a+=min(1000,max(1,round(gap*factor)))
    ed.append(a)
save('mesh',ed)
print(s,v,len(ed))
