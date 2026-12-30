"""Generate the two-line D1 patch from a verified local copy. No in-place edits."""
import argparse
from difflib import unified_diff
from hashlib import sha256
from pathlib import Path

REVISION = '6bd00c0ed64d64f5af07b3dea0a8b6f77981f0ce'
SOURCE = 'Library/undersampled_summary.py'
BEFORE = 'bf790b026ebf56e77a92734b6f5865610d15b049d87df8f88d6c11502c396aa3'
AFTER = '3f0789c320632aaf751bcbec1f155030c42fbefcdb8ba0b25fb8c57d53481786'
FULL = 'd83c380c0ac3ffb9870ce8c1fb7dd9e066862c5f4ba0393850c2b3cfe2ba5cb5'
TEST = 'tests/test_constant_sky.py'
REPLACEMENT = [
    "        S_scrambled = (np.einsum('vuij,vujk,vuk->vui', AhA_tensor, inv_tensor, BhM_tensor)\n",
    "                       - np.einsum('vuij,vujk,vuk->vui', BhB_tensor, inv_tensor, self.gtsm)).conj()\n",
]


def check(data, expected, label):
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"{label} hash mismatch. Use revision {REVISION} and LF line endings.")


def generate(repo, with_test=True):
    original = (repo / SOURCE).read_bytes()
    check(original, BEFORE, SOURCE)
    before = original.decode('utf-8').splitlines(keepends=True)
    after = before.copy()
    after[691:693] = REPLACEMENT
    check(''.join(after).encode(), AFTER, 'Edited module')
    text = f'diff --git a/{SOURCE} b/{SOURCE}\n'
    text += ''.join(unified_diff(before, after, f'a/{SOURCE}', f'b/{SOURCE}'))
    if with_test:
        test = Path(__file__).with_name('constant_sky.py').read_text().splitlines(keepends=True)
        text += f'diff --git a/{TEST} b/{TEST}\nnew file mode 100644\n'
        text += ''.join(unified_diff([], test, '/dev/null', f'b/{TEST}'))
        check(text.encode(), FULL, 'Patch and unit test')
    return text.encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkout', type=Path)
    parser.add_argument('output', type=Path, help='New file outside the checkout')
    parser.add_argument('--code-only', action='store_true', help='Omit the test file')
    args = parser.parse_args()
    content = generate(args.checkout, not args.code_only)
    if args.output.resolve().is_relative_to(args.checkout.resolve()):
        parser.error("Choose an output path outside the supplied source tree")
    with args.output.open('xb') as out:
        out.write(content)
    print(sha256(content).hexdigest(), args.output.name)


if __name__ == '__main__':
    main()
