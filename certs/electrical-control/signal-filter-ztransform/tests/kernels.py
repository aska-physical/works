"""Compare all available C implementations against independent integer filters."""

import ctypes as ct
from pathlib import Path
from random import Random
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[1]
LIBRARY = ROOT / "build" / "libdsp.so"
PATHS = ("auto", "scalar", "avx2", "avx512f")


def library():
    subprocess.run(["make", "-s", "build/libdsp.so"], cwd=ROOT, check=True)
    lib = ct.CDLL(str(LIBRARY))
    word = ct.POINTER(ct.c_int16)
    size = ct.c_size_t
    lib.dsp_available.argtypes = [ct.c_int]
    lib.dsp_fir.argtypes = [ct.c_int, word, size, word, size, word]
    lib.dsp_sos.argtypes = [ct.c_int, word, size, size, word, size, word, word]
    for function in (lib.dsp_available, lib.dsp_fir, lib.dsp_sos):
        function.restype = ct.c_int
    return lib


def array(words):
    return (ct.c_int16 * len(words))(*words)


def quantize(value):
    magnitude, remainder = divmod(abs(value), 2**14)
    if remainder >= 2**13:
        magnitude += 1
    return max(-32768, min(32767, -magnitude if value < 0 else magnitude))


def fir(samples, taps):
    """Scatter each sample's contributions into a truncated polynomial product."""
    sums = [0] * len(samples)
    for n, sample in enumerate(samples):
        for k, tap in enumerate(taps[:len(samples) - n]):
            sums[n + k] += tap * sample
    return list(map(quantize, sums))


def sos(samples, channels, sections, initial):
    """Use transposed sections with unbounded delay sums and rounded feedback."""
    state = initial.copy()
    result = [0] * len(samples)
    for c in range(channels):
        stream = samples[c::channels]
        for j, (b0, b1, b2, a1, a2) in enumerate(sections):
            delays = slice(4 * j * channels + c, 4 * (j + 1) * channels, channels)
            x1, x2, y1, y2 = initial[delays]
            d1 = b1 * x1 - a1 * y1 + b2 * x2 - a2 * y2
            d2 = b2 * x1 - a2 * y1
            out = [y1]
            for x in stream:
                y = quantize(b0 * x + d1)
                d1, d2 = b1 * x - a1 * y + d2, b2 * x - a2 * y
                out.append(y)
            state[delays] = [stream[-1], stream[-2] if len(stream) > 1 else x1,
                             out[-1], out[-2]]
            stream = out[1:]
        result[c::channels] = stream
    return result, state


class Kernels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lib = library()
        cls.counts = {i: [0] * 5 for i in range(len(PATHS)) if cls.lib.dsp_available(i)}
        if 0 not in cls.counts or 1 not in cls.counts:
            raise RuntimeError("missing automatic or scalar dispatch")

    @classmethod
    def tearDownClass(cls):
        for mode, totals in cls.counts.items():
            calls_f, outputs_f, calls_s, outputs_s, states = totals
            print(f"{PATHS[mode]} checked against Python int | FIR {calls_f} calls, "
                  f"{outputs_f} samples | SOS {calls_s} calls, {outputs_s} samples, "
                  f"{states} state words")

    def check_fir(self, samples, taps):
        reference = fir(samples, taps)
        n = len(samples)
        for mode, totals in self.counts.items():
            with self.subTest(path=PATHS[mode], frames=n, taps=len(taps)):
                output = array([71] * n)
                status = self.lib.dsp_fir(mode, array(samples), n, array(taps), len(taps), output)
                self.assertEqual(status, 0)
                self.assertEqual(list(output), reference)
                totals[0] += 1
                totals[1] += n

    def check_sos(self, samples, channels, sections, initial, blocks=None):
        """Pass the same C state buffer between blocks, checking every boundary."""
        reference, final = sos(samples, channels, sections, initial)
        streams = {mode: array(initial) for mode in self.counts}
        coeff = [v for row in sections for v in row]
        expected_state = initial
        start = 0
        for frames in blocks or [len(samples) // channels]:
            end = start + frames * channels
            block = samples[start:end]
            if blocks:
                _, expected_state = sos(block, channels, sections, expected_state)
            else:
                expected_state = final
            for mode, totals in self.counts.items():
                with self.subTest(path=PATHS[mode], frames=frames, channels=channels,
                                  sections=len(sections), offset=start):
                    output = array([-91] * len(block))
                    state = streams[mode]
                    status = self.lib.dsp_sos(mode, array(block), frames, channels,
                                              array(coeff), len(sections), state, output)
                    self.assertEqual(status, 0)
                    self.assertEqual(list(output), reference[start:end])
                    self.assertEqual(list(state), expected_state)
                    totals[2] += 1
                    totals[3] += len(output)
                    totals[4] += len(state)
            start = end
        self.assertEqual(start, len(samples))
        self.assertEqual(expected_state, final)

    def test_fir_lengths(self):
        rng = Random(18371)
        for length in (1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33,
                       63, 64, 65, 127, 128, 129, 255, 257):
            for frames in (1, 7, 8, 17, 31, 33, 127, 258, 513):
                bound = 32768 if frames % 2 == 0 else 1024
                taps = [rng.randrange(-bound, bound) for _ in range(length)]
                samples = [rng.randrange(-32768, 32768) for _ in range(frames)]
                self.check_fir(samples, taps)

    def test_fir_cancellation(self):
        for x in (-32768, 32767, -1234):
            self.check_fir([x] * 173, [-32768] * 64 + [32767] * 64)
        self.check_fir([32767, -32768] * 67, [32767] * 83)

    def test_ties_and_rails(self):
        samples = [-32768, -32767, -5, -3, -1, 0, 1, 3, 5, 32766, 32767] * 7
        for tap in (-32768, -8192, 8191, 8192, 8193, 32767):
            self.check_fir(samples, [tap])
            self.check_sos(samples, 11, [[tap, 0, 0, 0, 0]], [0] * 44)

    def test_sos_dimensions(self):
        rng = Random(15791)
        for channels in (1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 23, 32, 33):
            for frames in (1, 2, 7, 17, 89):
                for count in (1, 2, 4):
                    limit = 32768 if frames in (2, 17) else 8192
                    sections = [[rng.randrange(-limit, limit) for _ in range(5)]
                                for _ in range(count)]
                    initial = [rng.randrange(-32768, 32768) for _ in range(4 * channels * count)]
                    samples = [rng.randrange(-32768, 32768) for _ in range(channels * frames)]
                    self.check_sos(samples, channels, sections, initial)

    def test_sos_streaming(self):
        rng = Random(27109)
        sections = [[8192, 0, -4096, 3072, 512], [8192, 4096, 0, -8192, 6144],
                    [20480, 512, -3072, -2048, 1024]]
        blocks = [1, 3, 7, 41, 1]
        for channels in (1, 4, 8, 15, 16, 17):
            samples = [rng.randrange(-8192, 8192) for _ in range(channels * sum(blocks))]
            initial = [0] * (4 * channels * len(sections))
            self.check_sos(samples, channels, sections, initial)
            self.check_sos(samples, channels, sections, initial, blocks)

    def test_sos_extremes(self):
        for value in (-32768, 32767):
            samples = [value] * (33 * 17)
            initial = [value] * (4 * 17)
            for a in (-32768, 32767):
                self.check_sos(samples, 17, [[value, value, value, a, a]], initial)

    def test_zero_input_cycle(self):
        channels = 19
        initial = [0] * (2 * channels) + [4] * channels + [-4] * channels
        self.check_sos([0] * (channels * 65), channels, [[16384, 0, 0, 16384, 3072]],
                       initial, [1, 2, 3, 59])


if __name__ == "__main__":
    unittest.main()
