# =============================================================================
# ====================== CLASSES USED FOR THE SIMULATION ======================
# =============================================================================
import numpy as np
from dataclasses import dataclass
import logging

# ====================== SIMULATION EVENTS ==========================

@dataclass(order=True)
class event:
    t: float
    k: str
    qudit: any
    priority: int = 0

    def get_time(self):
        return self.t

    def get_kind(self):
        return self.k

    def get_qudit(self):
        return self.qudit

    def get_priority(self):
        return self.priority

# ======================= EVENT MANAGING =============================

class cap:
    def __init__(self):
        self.c = []

    def addE(self, e):
        first_events = []
        last_events = []

        if not self.c:
            self.c = [e]
        else:
            for evt in self.c:
                if evt.get_time() < e.get_time():
                    first_events.append(evt)
                elif evt.get_time() == e.get_time():
                    if evt.get_priority() > e.get_priority():
                        first_events.append(evt)
                    else:
                        last_events.append(evt)
                else:
                    last_events.append(evt)

            self.c = first_events + [e] + last_events

    def delE(self):
        if not self.c:
            logging.warning("delE called on empty CAP")
        else:
            self.c = self.c[1:]

    def nextE(self):
        if not self.c:
            logging.warning("nextE called on empty CAP")
        else:
            return self.c[0]

    def showE(self):
        for e in self.c:
            print("Time =", e.get_time(), "Kind =", e.get_kind(), "Priority =", e.get_priority())

# ====================== TIME-BIN QUDIT STATES =============================

class qudit:
    def __init__(self, T, discretization, initial_time, laser_power):
        self.T = T
        self.deltat = discretization
        self.Ti = initial_time
        self.Pavg = laser_power

        self.time = [initial_time + i * self.deltat for i in range(int(self.T / self.deltat))]
        self.optical_power = [self.Pavg] * len(self.time)

    def advance_in_time(self, delta_t):
        if delta_t < 0:
            logging.warning("advance_in_time called with negative delta_t")

        self.Ti += delta_t
        self.time = [self.Ti + i * self.deltat for i in range(int(self.T / self.deltat))]

    def get_power(self):
        return self.optical_power

    def get_timevector(self):
        return self.time

    def set_power(self, power):
        self.optical_power = power

# ====================== INTENSITY MODULATOR =============================

class IM:
    def __init__(self, Vpi, Vpp, Vbias, A, T, InsertionLoss, bitstring, phi=1.3, NDim=4):
        self.Vpi = Vpi
        self.Vpp = Vpp
        self.Vbias = Vbias
        self.T = T
        self.A = A
        self.IL = InsertionLoss  # in dB
        self.phi = phi
        self.NDim = NDim

        self.phases = self._generate_phases(bitstring)

    def _generate_phases(self, bitstring):
        phase_map = {
            0: 0,
            1: -np.pi / 2 if self.NDim == 4 else -np.pi,
            2: -np.pi,
            3: -3 * np.pi / 2
        }
        return [phase_map.get(bit, 0) for bit in bitstring]

    def transferfunction(self, Vt, OP, dB=True):
        if not dB:
            max_attenuation = 1 / (10 ** (abs(self.A) / 10))
            attenuation_factor = max_attenuation + ((1 - max_attenuation) / 2) * (1 - np.cos(np.pi * (Vt / self.Vpi) - self.phi))
            return OP * attenuation_factor
        else:
            return (self.A / 2) * (1 + np.cos(np.pi * (Vt / self.Vpi) - self.phi))

    def createwvfm4D(self, t, phase):
        f = 1 / self.T
        tmod = t % self.T

        if phase == 0 and tmod <= 1 / (4 * f):
            return self.Vpp * np.sin(2 * np.pi * 2 * f * t) + self.Vbias
        elif phase == -np.pi / 2 and 1 / (4 * f) <= tmod <= 1 / (2 * f):
            return self.Vpp * np.sin(2 * np.pi * 2 * f * t - np.pi) + self.Vbias
        elif phase == -np.pi and 1 / (2 * f) <= tmod <= 3 / (4 * f):
            return self.Vpp * np.sin(2 * np.pi * 2 * f * t) + self.Vbias
        elif phase == -3 * np.pi / 2 and 3 / (4 * f) <= tmod <= 1 / f:
            return self.Vpp * np.sin(2 * np.pi * 2 * f * t - np.pi) + self.Vbias
        return self.Vbias

    def createwvfm2D(self, t, phase):
        f = 1 / self.T
        tmod = t % self.T

        if phase == 0 and tmod <= 1 / (2 * f):
            return self.Vpp * np.sin(2 * np.pi * f * t) + self.Vbias
        elif phase == -np.pi and tmod > 1 / (2 * f):
            return self.Vpp * np.sin(2 * np.pi * f * t - np.pi) + self.Vbias
        return self.Vbias

    def attenuate(self, b):
        time_vector = b.get_timevector()
        OPinitial = b.get_power()
        OPfinal = [1] * len(OPinitial)

        for i, t in enumerate(time_vector):
            nbit = int(t // self.T)
            phase = self.phases[nbit]

            if self.NDim == 4:
                drivingpulse = self.createwvfm4D(t, phase)
            elif self.NDim == 2:
                drivingpulse = self.createwvfm2D(t, phase)

            OPfinal[i] = self.transferfunction(drivingpulse, OPinitial[i], False)

        b.set_power(OPfinal)

    def apply_insertionloss(self, b):
        OPinitial = b.get_power()
        OPfinal = [i * 10 ** (-self.IL / 10) for i in OPinitial]
        b.set_power(OPfinal)

    def return_modulation(self, time_vector, dB):
        att_modulation = np.empty(len(time_vector))

        for i, t in enumerate(time_vector):
            nbit = int(t // self.T)
            phase = self.phases[nbit]

            if self.NDim == 4:
                drivingpulse = self.createwvfm4D(t, phase)
            elif self.NDim == 2:
                drivingpulse = self.createwvfm2D(t, phase)

            att_modulation[i] = self.transferfunction(drivingpulse, 1, dB)

        return att_modulation