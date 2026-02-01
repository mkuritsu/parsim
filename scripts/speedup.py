
with open('table.txt', 'r') as table:
    lines = table.readlines()

commands = []
serial_times = []
thread_times = {1: [], 2: [], 4: [], 6:[], 8: []}

for l in lines:
    cols = l.strip().split('&')
    command = cols[1]
    serial_time = float(cols[2].strip())
    threads_times = [float(cols[i].strip()) for i in range(3, 8)]
    commands.append(command)
    serial_times.append(serial_time)
    for i, thread_time in zip([1, 2, 4, 6, 8], threads_times):
        thread_times[i].append(thread_time)


speedups = {1: [], 2: [], 4: [], 6:[], 8: []}
for i in range(len(commands)):
    for threads in [1, 2, 4, 6, 8]:
        speedups[threads].append(serial_times[i] / thread_times[threads][i])


latex_table = ""
for i in range(len(commands)):
    latex_table += f"{i+1} & "
    latex_table += f"{commands[i]} & "
    latex_table += " & ".join([f"{speedups[threads][i]:.6f}" for threads in [1, 2, 4, 6, 8]])
    latex_table += " \\\\ \\hline \n"

print(latex_table)