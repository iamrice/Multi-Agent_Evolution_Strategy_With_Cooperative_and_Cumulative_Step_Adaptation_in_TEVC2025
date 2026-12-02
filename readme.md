
## Requirements

- A C++11 compiler (g++ or clang++)
- [Eigen 3](https://eigen.tuxfamily.org/) (header-only). Make sure the Eigen headers are on the include path, e.g. add `-I /path/to/eigen3` to the compile commands below.
- [nlohmann/json](https://github.com/nlohmann/json) is bundled in `./util/json.hpp`; no extra installation is needed.

## Usage

When test on benchmark functions：
```
cd ./main
g++ -std=c++11 -O2 CCSA_DES.cpp ../Benchmarks/Benchmarks.cpp ../Benchmarks/WSN_Benchmarks.cpp -o test
./test F1 (You can replace ‘F1‘ by other functions，just refer to the file “./Benchmarks/default_config.json“)
```

When test on application problems：

```
cd ./main
g++ -std=c++11 -O2 CCSA_DES_wsn.cpp ../Benchmarks/WSN_Benchmarks.cpp ../Benchmarks/Benchmarks.cpp -o wsn_task
./wsn_task WSN_location_RSS_3d_16s_10t (You can replace it by other application problems，just refer to the file ‘./Benchmarks/default_config.json‘)
```

Optional arguments: `./test <function> [run_idx] [seed] [output_dir]`. `run_idx` is used in the name of the log file (`output/ex01_CCSA-DES_<function>_<run_idx>`), `seed` fixes the random seed (the same seed reproduces the same run), and `output_dir` changes the log directory (default `../output`). The log file has one line per 100 iterations: global fitness, iteration, evaluations per agent, disagreement, mean step size, mean momentum norm, communication amount.

To repeat all experiments of the paper (F1-F9 and the five WSN problems, 25 independent runs each) and build a summary table of the results:

```
scripts/run_all.sh 8            # 8 runs in parallel; resumable, logs go to results/raw/
python3 scripts/summarize.py    # writes results/summary.md
```

## Erratum (勘误)

In the published paper, the values of the two step-size adaptation rates **r1** and **r2** were mistakenly swapped. The correct settings are the ones used in this repository:

| Symbol in paper | Variable in code (`main/CCSA_DES.cpp`, `main/CCSA_DES_wsn.cpp`) | Value in paper (incorrect) | Correct value (used in code) |
|---|---|---|---|
| r1 | `local_rate` | 0.01 | **0.001** |
| r2 | `rate` | 0.001 | **0.01** |

All experimental results reported in the paper were obtained with the correct values above (i.e., r1 = 0.001, r2 = 0.01). Please refer to the code in this repository as the authoritative parameter configuration.

## Reference

[T. -Y. Chen, W. -N. Chen, J. -K. Hao, Y. Wang and J. Zhang, "Multiagent Evolution Strategy With Cooperative and Cumulative Step Adaptation for Black-Box Distributed Optimization," in IEEE Transactions on Evolutionary Computation, vol. 29, no. 6, pp. 2819-2833, Dec. 2025, doi: 10.1109/TEVC.2025.3525713.](https://ieeexplore.ieee.org/document/10824905)

## Authors

**Wei-Neng Chen** (Senior Member, IEEE)
South China University of Technology, China.
Email: cschenwn@scut.edu.cn

**Wei-Neng Chen** received the bachelor’s and Ph.D. degrees in computer science from Sun Yat-sen University, Guangzhou, China, in 2006 and 2012, respectively. Since 2016, he has been a Full Professor with the School of Computer Science and Engineering, South China University of Technology, Guangzhou. He has coauthored over 100 international journal and conference papers, including more than 70 papers published in the IEEE TRANSACTIONS journals. His current research interests include computational intelligence, swarm intelligence, network science, and their applications. Dr. Chen was a recipient of the IEEE Computational Intelligence Society Outstanding Dissertation Award in 2016 and the National Science Fund for Excellent Young Scholars in 2016. He was also a PI of the National Science and Technology Innovation 2030—the Next Generation Artificial Intelligence Key Project. He is currently the Vice-Chair of the IEEE Guangzhou Section, and the Chair of IEEE SMC Society Guangzhou Chapter. He is also a Committee Member of the IEEE CIS Emerging Topics Task Force. He serves as an Associate Editor for the IEEE TRANSACTIONS ON NEURAL NETWORKS AND LEARNING SYSTEMS and the Complex and Intelligent Systems.

**Tai-You Chen** (Student Member, IEEE)
South China University of Technology, China.
Email: cstaiutan@mail.scut.edu.cn

**Tai-You Chen** received the bachelor’s degree in computer science and technology from the South China University of Technology, Guangzhou, China, in 2022, where he is currently pursuing the Ph.D. degree in computer science and technology with the School of Computer Science and Engineering.  His current research interests include swarm intelligence, evolutionary computation, consensus-based distributed optimization, multi-agent systems, and their applications in real-world problems.
