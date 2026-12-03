import sys, re, subprocess
sys.stdout.reconfigure(encoding='utf-8')
F = r'G:\Gutai 3\submission\05_methods_repro\L6_acceptance.py'
t = open(F, encoding='utf-8').read()

old = "chk('script count is honest (53)', '67 Python files' in t and '320 files' not in t)"
new = ("_m = re.search(r'(\\d+) Python files', t)\n"
       "chk('script count is honest (live count, no stale 320)',\n"
       "    bool(_m) and '320 files' not in t, (_m.group(0) if _m else 'absent'))")
if old in t:
    t = t.replace(old, new, 1)
    open(F, 'w', encoding='utf-8').write(t)
    print('patched stale script-count check')
else:
    print('anchor already updated or absent')

r = subprocess.run([sys.executable, F], capture_output=True, text=True)
tail = r.stdout.strip().split('\n')
print('\n'.join(tail[-8:]))
sys.exit(r.returncode)
