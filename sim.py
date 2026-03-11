import random
from sim_classes import Event
from sim_classes import Qudit
from sim_classes import EventQueue
from sim_classes import IM

from config import (
    CONVERSION_GAIN,
    LOSS_AT_INSERTION,
    REFLECTION_LOSS,
    OTHER_LOSS
)

def sim(
    N_bits,
    troundtrip,
    Vpi,
    Vpp,
    Vbias,
    A,
    T,
    IL,
    phi,
    discretization,
    laser_power,
    input_bitstr=None,
    NDim=4,
    seed=None
):

    if seed is not None:
        random.seed(seed)

    if input_bitstr is not None:
        bit_string = input_bitstr
        N_bits = len(input_bitstr)

    else:
        bit_string = [random.randint(0, NDim - 1) for _ in range(N_bits)]

    intensity_modulator = IM(Vpi, Vpp, Vbias, A, T, IL, bit_string, phi, NDim)
    current_time = 0

    queue = EventQueue()
    queue.add_event(Event(current_time, "Emit Bit", None, 1))

    bits_dictionary = {}
    current_bit = 0

    period = T / NDim

    while current_bit < N_bits:
        ce = queue.pop_event()

        current_time = ce.time
        kind = ce.kind
        qudit = ce.qudit

        if kind == "Emit Bit":
            queue.add_event(Event(current_time + T, "Emit Bit", None))
            power_inserted = laser_power * 10 ** (-LOSS_AT_INSERTION / 10)
            b = Qudit(T, discretization, current_time, power_inserted)
            queue.add_event(Event(current_time, "First Enter IM", b))

            bits_dictionary[current_bit] = b
            current_bit += 1

        elif kind == "First Enter IM":
            intensity_modulator.apply_insertionloss(qudit)
            intensity_modulator.attenuate(qudit)

            qudit.advance_in_time(troundtrip * period)

            queue.add_event(
                Event(current_time + troundtrip * period, "Second Enter IM", qudit, priority=1)
            )

        elif kind == "Second Enter IM":
            OP_before = qudit.get_power()

            OP_after = OP_before * 10 ** (-REFLECTION_LOSS / 10)

            qudit.set_power(OP_after)

            intensity_modulator.apply_insertionloss(qudit)
            intensity_modulator.attenuate(qudit)

            queue.add_event(Event(current_time, "Detect", qudit))

        elif kind == "Detect":
            OP_before = qudit.get_power()
            OP_after = OP_before * 10 ** (-(OTHER_LOSS+LOSS_AT_INSERTION)/ 10)
            OP_volts = OP_after * CONVERSION_GAIN
            qudit.set_power(OP_volts)

    return bit_string, bits_dictionary



          




