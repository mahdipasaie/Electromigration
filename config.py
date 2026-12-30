"""Illustrative dimensions in micrometres. Edit these defaults or use the CLI."""
from dataclasses import dataclass

@dataclass(frozen=True)
class Config:
    length: float = 32.
    rail: float = 2.
    height: float = 10.
    width: float = 4.
    pitch: float = 14.
    depth: float = 4.      # constant thickness perpendicular to the drawing
    radius: float = 0.    # centred circular cavity, left via
    current: float = 0.01 # total current in amperes
    size: float = 0.42    # nominal mesh spacing

    @property
    def centres(self):
        return ((self.length-self.pitch)/2, (self.length+self.pitch)/2)

    def check(self):
        if not (self.width < self.pitch < self.length-self.width and
                0 <= self.radius < self.width/2 and 2*self.radius < self.height and
                min(self.width,self.height,self.depth,self.current,self.rail,self.size)>0):
            raise ValueError("Check via clearance, dimensions, current and mesh size.")
