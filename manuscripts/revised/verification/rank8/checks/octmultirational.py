"""A rational character sum in the case of companion three."""
import octmultiexception
import octmultisplit


def check(catalogue, records, flags):
    if not __debug__:
        raise SystemExit("Assertions are required")
    cat = [tuple(map(int, line.split())) for line in catalogue.read_text().splitlines()]
    assert len(cat) == 15159
    data, marks = records.read_bytes(), flags.read_bytes()
    assert len(data) == 14*len(marks) and len(marks) == 1816
    pairs = 0
    for j, flag in enumerate(marks):
        p = int.from_bytes(data[14*j:14*j+2], "little")
        assert 1 <= p <= len(cat)
        row = cat[p-1]
        if flag == 4:
            assert row[9] == 32768
            continue
        assert flag == 19 and row[7] == 32768
        r = row[11]
        x60 = data[14*j+3] - 32
        assert (r-4096) % 8192 == 0 and x60 % 8 == 0
        pairs += 1
    assert pairs == 896


def run():
    check(octmultisplit.projection(), octmultiexception.records(),
          octmultiexception.supports())
    print("Conductor 120. Excluded the two small groups with companion three.")


if __name__ == "__main__":
    run()
