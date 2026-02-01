exec_type=$1
num_threads=$2
IFS=$'\n' read -d '' -r -a samples < "samples.txt"

if [[ $exec_type = "serial" ]]; then
    echo "Running serial"
    for sample in "${samples[@]}"; do
        echo "./parsim $sample"
        ./parsim $sample
    done

elif [[ $exec_type = "omp" ]]; then
    if [[ $2 -eq 0 ]]; then
        echo "You need to specifyt the number of threads!"
    else
        export OMP_NUM_THREADS=$num_threads
        echo "Running OpenMP with $num_threads threads"
        for sample in "${samples[@]}"; do
            echo "./parsim-omp $sample"
            ./parsim-omp $sample
        done
    fi
else
    echo "Invalid exec_type!"
fi
