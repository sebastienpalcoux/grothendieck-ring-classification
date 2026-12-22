"""Certificate for contact at three in the three-column profile."""
from octmultifivecontactbound import check_line


def verify():
    profile = (224, 256, 0, 192, 64, 128, 128, 256, 0, 128, 128, 128, 128,
               -128, 192, 0, -32)
    certificate = (
        39230769, 9230769, -4568998, 1322971, 1, 1428571,
        182986019, 103276442, 46417108, -23183430,
        6750888, 15349336, 6192937, 9109707, 6739219, 17903294, 11373666,
    )
    check_line((0, 0, *profile, *certificate))
    if __name__ == "__main__":
        print("Three-column contact certificate verified.")


def run():
    from octmultifivecase import verify_all
    verify_all()
    print("Conductor 120, valuation six. The three-column tests leave at most 208 assignments.")


if __name__ == "__main__":
    verify()
