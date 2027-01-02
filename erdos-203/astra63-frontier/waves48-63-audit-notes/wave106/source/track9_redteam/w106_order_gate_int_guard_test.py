import json


def validate_strict_int_fields(record):
    expected = {"M": 60, "groups": 308, "center_states": 5005, "worst_U_size": 1700}
    for k, v in expected.items():
        val = record.get(k)
        if type(val) is not int or val != v:
            return False, f"W106_ERR_NON_INT_OR_MISMATCH:{k}"
    return True, "OK"


def main():
    good = {"M": 60, "groups": 308, "center_states": 5005, "worst_U_size": 1700}
    ok, msg = validate_strict_int_fields(good)
    if not ok:
        raise RuntimeError(f"Good fixture rejected: {msg}")
    rejected = {}
    for k in ("M", "groups", "center_states", "worst_U_size"):
        bad = dict(good)
        bad[k] = float(good[k])
        ok_b, msg_b = validate_strict_int_fields(bad)
        if ok_b:
            raise RuntimeError(f"Float spoof accepted for {k}")
        rejected[k] = msg_b
    print(json.dumps({"good": msg, "float_spoofs_rejected": rejected}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
