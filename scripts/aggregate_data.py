import sys
import matplotlib.pyplot as plt


exec_name = './parsim'
samples = []
times = {}
should_plot = False

if len(sys.argv) == 2 and sys.argv[1] == 'plot':
    should_plot = True


def read_times(filename):
    with open(filename, 'r') as f:
        return [t.strip()[:-1] for t in f.readlines()]
    

with open('samples.txt', 'r') as f:
    samples = [s.strip() for s in f.readlines()]


time_keys = ['serial', 'omp-1t', 'omp-2t', 'omp-4t', 'omp-6t', 'omp-8t']
for k in time_keys:
    times[k] = read_times(f'{k}.txt')

for sample, st, omp1t, omp2t, omp4t, omp6t, omp8t in zip(samples, *[times[k] for k in time_keys]):
    max_sample_len = max([len(s) for s in samples])
    max_t_lens = [max([len(t) for t in times[k]]) for k in time_keys]
    print(f'{exec_name} {sample: <{max_sample_len}} & {st: <{max_t_lens[0]}} & {omp1t: <{max_t_lens[1]}} & {omp2t: <{max_t_lens[2]}} & {omp4t: <{max_t_lens[3]}} & {omp6t: <{max_t_lens[4]}} & {omp8t: <{max_t_lens[5]}} \\\\ \\hline')


if should_plot:
    plt.figure(figsize=(15, 4))
    xs = range(1, len(samples)+1)

    for k in time_keys:
        ys = [float(y) for y in times[k]]
        plt.plot(xs, ys, label=k)

    plt.xlabel('Sample')
    plt.ylabel('Time (s)')
    plt.legend()
    plt.savefig('plot.png')
    plt.show()
