"""Canonical stream parser. Only a fully verified stream receives a digest."""
import hashlib
import re
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bloch
import elastic
import frames
import ssh

ARITY = {"chain": 6, "gap": 6, "layers": 7, "frame": 1, "hinge": 5, "stable": 2,
         "mixture": 9, "ssh": 5, "wall": 5}
DOMAINS = (bloch, elastic, frames, ssh)
MODELS = {"chain": bloch, "gap": bloch, "layers": bloch, "frame": frames,
          "hinge": elastic, "stable": elastic, "mixture": elastic, "ssh": ssh, "wall": ssh}
LIMIT = 2**127 - 1
NUMBER = re.compile(r"-?[0-9]{1,39}(?:/[0-9]{1,39})?")


def parse(text):
    if not NUMBER.fullmatch(text):
        raise ValueError("expected rational")
    value = Fraction(text)
    if str(value) != text or max(abs(value.numerator), value.denominator) > LIMIT:
        raise ValueError("noncanonical or out-of-range rational")
    return value


def encode(values):
    fields = []
    for x in values:
        if type(x) not in (int, Fraction) or max(abs(x.numerator), x.denominator) > LIMIT:
            raise ValueError("invalid witness value")
        fields.append(str(x))
    return " ".join(fields)


def render(tag, args):
    if tag not in ARITY or len(args) != ARITY[tag]:
        raise ValueError("invalid tag or arity")
    key = tag + " " + encode(args)
    return key, encode(MODELS[tag].check(tag, args))


def generate():
    records = sorted(render(tag, args) for module in DOMAINS for tag, args in module.cases())
    yield f"certs 1 {len(records)}\n".encode("ascii")
    for key, witness in records:
        yield f"{key} {witness}\n".encode("ascii")


def verify(stream):
    sha = hashlib.sha256()

    def line():
        data = stream.readline(65538)
        if len(data) > 65537 or not data.endswith(b"\n"):
            raise ValueError("missing or excessive line")
        sha.update(data)
        return data[:-1].decode("ascii")

    header = line()
    if not re.fullmatch(r"certs 1 [1-9][0-9]{0,5}", header):
        raise ValueError("header")
    count = int(header[8:])
    if count > 100000:
        raise ValueError("record count")
    previous = ""
    for index in range(count):
        try:
            row = line()
            tag = row.partition(" ")[0]
            if tag not in ARITY:
                raise ValueError("unknown model")
            fields = row.split(" ", ARITY[tag] + 1)
            args = tuple(map(parse, fields[1:-1]))
            key, witness = render(tag, args)
            if key <= previous:
                raise ValueError("duplicate or unordered input")
            if fields[-1] != witness:
                raise ValueError("certificate mismatch")
            previous = key
        except (ValueError, ArithmeticError) as error:
            raise ValueError(f"line {index + 2}: {error}") from error
    if stream.read(1):
        raise ValueError("extra bytes")
    return sha.hexdigest()


def main():
    if len(sys.argv) != 2:
        raise ValueError("usage: verify.py FILE|--generate")
    if sys.argv[1] == "--generate":
        sys.stdout.buffer.writelines(generate())
    else:
        with open(sys.argv[1], "rb") as stream:
            print(verify(stream))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, ArithmeticError) as exc:
        sys.exit(str(exc))
