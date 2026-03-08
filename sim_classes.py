import numpy as np
from dataclasses import dataclass
from typing import Any
import logging

# ====================== SIMULATION EVENTS ==========================

@dataclass(order=True)
class Event:
    time: float
    kind: str
    qudit: Any
    priority: int = 0

# ======================= EVENT QUEUE =============================

class EventQueue:
    def __init__(self):
        self.events = []

    def add_event(self, e: Event):
        first = []
        last = []

        if not self.events:
            self.events = [e]
            return

        for evt in self.events:
            if evt.time < e.time:
                first.append(evt)

            elif evt.time == e.time:

                if evt.priority > e.priority:
                    first.append(evt)
                else:
                    last.append(evt)

            else:
                last.append(evt)

        self.events = first + [e] + last

    def pop_event(self):
        if not self.events:
            raise RuntimeError("EventQueue is empty")

        e = self.events[0]
        self.events = self.events[1:]
        return e

    def peek_event(self):
        if not self.events:
            raise RuntimeError("EventQueue is empty")

        return self.events[0]

    def show_events(self):
        for e in self.events:
            print("Time =", e.time, "Kind =", e.kind, "Priority =", e.priority)


# ====================== TIME-BIN QUDIT =============================
class Qudit:
    def __init__(self, T, discretization, initial_time, laser_power):
        if discretization <= 0:
            raise ValueError("discretization must be positive")

        self.T = T
        self.dt = discretization
        self.Ti = initial_time
        self.Pavg = laser_power

        self.time = np.arange(initial_time, initial_time + T, discretization)
        self.optical_power = np.full(len(self.time), laser_power)

    def advance_in_time(self, delta_t):
        if delta_t < 0:
            logging.warning("advance_in_time called with negative delta_t")

        self.Ti += delta_t
        self.time = np.arange(self.Ti, self.Ti + self.T, self.dt)

    def get_power(self):
        return self.optical_power

    def get_timevector(self):
        return self.time

    def set_power(self, power):
        self.optical_power = power


# ====================== INTENSITY MODULATOR =============================
class IM:
    def __init__(self, Vpi, Vpp, Vbias, A, T, insertion_loss, bitstring, phi=1.3, NDim=4):
        self.Vpi = Vpi
        self.Vpp = Vpp
        self.Vbias = Vbias
        self.T = T
        self.A = A
        self.IL = insertion_loss
        self.phi = phi
        self.NDim = NDim

        self.phases = self._generate_phases(bitstring)

    def _generate_phases(self, bitstring):
        if self.NDim == 4:
            phase_map = {
                0: 0,
                1: -np.pi / 2,
                2: -np.pi,
                3: -3 * np.pi / 2
            }

        elif self.NDim == 2:
            phase_map = {
                0: 0,
                1: -np.pi
            }

        else:
            raise ValueError("Unsupported NDim")

        return [phase_map.get(bit, 0) for bit in bitstring]

    def transferfunction(self, Vt, OP, dB=True):
        if not dB:

            max_attenuation = 1 / (10 ** (abs(self.A) / 10))

            attenuation_factor = max_attenuation + \
                ((1 - max_attenuation) / 2) * \
                (1 - np.cos(np.pi * (Vt / self.Vpi) - self.phi))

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

    def attenuate(self, b: Qudit):
        time_vector = b.get_timevector()
        OPinitial = b.get_power()

        OPfinal = np.zeros(len(OPinitial))

        for i, t in enumerate(time_vector):
            nbit = int(t // self.T)

            if nbit >= len(self.phases):
                continue
            phase = self.phases[nbit]

            if self.NDim == 4:
                drivingpulse = self.createwvfm4D(t, phase)

            elif self.NDim == 2:
                drivingpulse = self.createwvfm2D(t, phase)

            OPfinal[i] = self.transferfunction(drivingpulse, OPinitial[i], False)

        b.set_power(OPfinal)

    def apply_insertionloss(self, b: Qudit):
        OPinitial = b.get_power()
        OPfinal = OPinitial * 10 ** (-self.IL / 10)

        b.set_power(OPfinal)

    def return_modulation(self, time_vector, dB):
        att_modulation = np.empty(len(time_vector))

        for i, t in enumerate(time_vector):
            nbit = int(t // self.T)

            if nbit >= len(self.phases):
                att_modulation[i] = 0
                continue

            phase = self.phases[nbit]

            if self.NDim == 4:
                drivingpulse = self.createwvfm4D(t, phase)

            elif self.NDim == 2:
                drivingpulse = self.createwvfm2D(t, phase)

            att_modulation[i] = self.transferfunction(drivingpulse, 1, dB)
        return att_modulation
