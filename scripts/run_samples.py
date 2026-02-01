import subprocess

is_serial = False

samples: list[tuple[str, str]] = []
with open('examples.txt', 'r') as f:
    for arg, pos, col in zip(f, f, f):
        if arg.startswith('./parsim') and not is_serial:
            is_serial = True
            print('SERIAL DETECTED. RUNNING IN MULTIPLE PROCESSES')
        samples.append((arg, pos + col))

def check_process(p, s, expect):
    stdout, stderr = p.communicate()
    print(s, end='')
    print(stdout.decode('utf-8'), end='')
    if expect == stdout.decode('utf-8'):
        print('\033[92m✓ OK', stderr.decode('utf-8'), '\033[0m')
    else:
        print('\033[91m✗ ERROR', stderr.decode('utf-8'), end='')
        print('Expected:', expect.strip())
        print('GOTTEN:', stdout.decode('utf-8').strip())
        print('\033[0m')


processes: list[tuple[str, subprocess.Popen]] = []
for s in samples:
    args = s[0].strip().split(' ')
    p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if not is_serial:
        check_process(p, s[0], s[1])
    else:
        processes.append((s, p))

if is_serial:
    for s, p in processes:
        check_process(p, s[0], s[1])
