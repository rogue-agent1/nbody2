#!/usr/bin/env python3
"""N-body gravitational simulation — zero deps."""
import math
class Body:
    def __init__(self,x,y,vx,vy,mass):
        self.x=x;self.y=y;self.vx=vx;self.vy=vy;self.mass=mass
def simulate(bodies,dt=0.01,steps=100,G=6.674e-11):
    for _ in range(steps):
        for i,a in enumerate(bodies):
            ax=ay=0
            for j,b in enumerate(bodies):
                if i==j:continue
                dx=b.x-a.x;dy=b.y-a.y;r=math.sqrt(dx*dx+dy*dy+1e-10)
                f=G*b.mass/(r*r*r)
                ax+=f*dx;ay+=f*dy
            a.vx+=ax*dt;a.vy+=ay*dt
        for b in bodies:b.x+=b.vx*dt;b.y+=b.vy*dt
    return bodies
def total_energy(bodies,G=6.674e-11):
    ke=sum(0.5*b.mass*(b.vx**2+b.vy**2) for b in bodies)
    pe=0
    for i in range(len(bodies)):
        for j in range(i+1,len(bodies)):
            dx=bodies[j].x-bodies[i].x;dy=bodies[j].y-bodies[i].y
            r=math.sqrt(dx*dx+dy*dy+1e-10)
            pe-=G*bodies[i].mass*bodies[j].mass/r
    return ke+pe
def test():
    sun=Body(0,0,0,0,1.989e30);earth=Body(1.496e11,0,0,29783,5.972e24)
    e0=total_energy([sun,earth])
    simulate([sun,earth],dt=86400,steps=10)
    e1=total_energy([sun,earth])
    assert abs((e1-e0)/e0)<0.01,"Energy should be roughly conserved"
    print(f"Energy conservation: {abs((e1-e0)/e0)*100:.2f}% drift")
    print("All tests passed!")
if __name__=="__main__":test()
