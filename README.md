# Mean sojourn times in discriminatory processor sharing are monotone in the weights

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

In 2006 B. Kim and J. Kim asked how the weights in a queue that serves all jobs at the same time change the
mean number of jobs [1]. The paper in this repository, [paper.tex](paper.tex), proves their conjecture and says
what happens to every single class. Zixuan He proved the conjecture independently, in a preprint of 24 December
2026 [10].

The paper is on Hexagon: [hexagon:2612.10480](https://hexagonmath.org/2612.10480).

## The queue

One server works on all jobs that are present. The jobs belong to classes, and every class has a weight. A job
of a class with weight 4 gets four times as much of the server as a job of a class with weight 1. When a job
arrives or leaves, the shares change at once. This is called discriminatory processor sharing.

Jobs arrive at random. In the main part of the paper the amount of work in a job is random too, with an
exponential distribution whose mean depends on the class. The sojourn time of a job is the time from its
arrival to its departure.

## The question and the answer

What happens if one class gets a higher weight? Its jobs get a larger share, but they also leave earlier, and
then more is left for the others. In the mean over a long time the answer is simple, for every number of
classes:

- the mean sojourn time of this class gets shorter;
- the mean sojourn time of every other class gets longer.

The conjecture follows from this. Number the classes such that the mean size of the jobs grows from class to
class. If all the ratios (weight of class 1)/(weight of class 2), (weight of class 2)/(weight of class 3) and so
on stay equal or grow, then the mean number of jobs in the queue does not grow. The same is true for mean costs
if the classes are numbered such that (cost per unit of time)/(mean size) falls from class to class.

An example with three classes whose jobs have the mean sizes 1/2, 1 and 2, each class with 30 percent of the
capacity of the server:

| Weights | Mean time, class 1 | Mean time, class 2 | Mean time, class 3 | Mean number of jobs |
| --- | --- | --- | --- | --- |
| 1 : 1 : 1 | 5.000 | 10.000 | 20.000 | 9.000 |
| 4 : 1 : 1 | 1.938 | 11.130 | 21.932 | 7.792 |
| 4 : 2 : 1 | 2.251 | 7.620 | 25.130 | 7.406 |
| 100 : 10 : 1 | 0.850 | 4.177 | 29.973 | 6.259 |

The same proof works for a second queue, in which one customer is served after the other and the next one is
chosen at random with the weights of the classes. There the statements are about the mean waiting times, and the
service times can have any distribution with finite variance.

## The idea of the proof

The mean sojourn times are known to solve a system of linear equations [2]. The paper writes the solution with mean
values of exp(-x |L + U - U'|), where U and U' are sums of a random number of random terms and L is one more
random variable. A higher weight of one class shrinks some of the terms. Because all the laws involved have a
single peak at 0, this makes the mean values larger. Section 8 of the paper explains what U and L mean in the
queue, and gets a formula for all distributions of the job sizes with finite variance from that.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The program solves the linear equations with fractions, without rounding, for 600 random queues with 2
to 6 classes and tests the statements on the solutions. It also compares the formula with the solutions and
recomputes the table in the paper.

    python3 second_check.py

This takes less than a minute. It shares no code with the first program and does not use the linear equations. It
computes the long run behavior of a few queues from their rules alone and compares the result with the formulas.
Both programs run on GitHub after every change.

The programs only cover examples. That the statements hold in general rests on the proof, which does not use them.

## Earlier work

- B. Kim and J. Kim [1] proved the case where one of the two queues has equal weights. The case of two classes
  follows from the formulas of Fayolle, Mitrani and Iasnogorodski [2].
- N. Osipova [3] proved the conjecture for classes whose mean sizes are sufficiently different.
- Zixuan He [10] proved the conjecture for every number of classes, also for mean costs, in a preprint that was
  posted on 24 December 2026. The proof is another one. It needs the condition that (weight)/(mean size) does not
  grow from class to class. The paper here has no such condition. It also has the statement about a single class,
  the formula, the second queue and the other distributions of the job sizes, which are not in that preprint.
- I. M. Verloop, U. Ayesta and S. C. Borst [4] conjectured more, namely the same comparison at every point in time
  and also for generalized processor sharing. B. Kim, J. Kim and J. Kim [5] found counterexamples to this. The
  long run statement that is proved here is weaker. B. Kim [6] stated it again as an open problem in 2022.
- J. Doncel, U. Ayesta, O. Brun and B. Prabhu [8] call the statement about a single weight known and refer to a survey.
  That survey has it for two classes. No earlier proof of the statement about a single weight for more classes is known
  to the author.
- The equations for the second queue are due to M. Haviv and J. van der Wal [7]. A. Izagirre, I. M. Verloop and
  U. Ayesta [9] proved the statement about the mean waiting time for two classes and for a server that is almost
  always busy.

How the work was made is stated in the Acknowledgments of the paper.

1. B. Kim and J. Kim, [Comparison of DPS and PS systems according to DPS
   weights](https://doi.org/10.1109/LCOMM.2006.1673012), *IEEE Communications Letters* 10 (2006), 558-560.
2. G. Fayolle, I. Mitrani and R. Iasnogorodski, [Sharing a processor among many job
   classes](https://doi.org/10.1145/322203.322212), *Journal of the ACM* 27 (1980), 519-532.
3. N. Osipova, [Comparison of the discriminatory processor sharing policies](https://arxiv.org/abs/0803.2129), INRIA
   Research Report 6475, 2008.
4. I. M. Verloop, U. Ayesta and S. C. Borst, [Monotonicity properties for multi-class queueing
   systems](https://doi.org/10.1007/s10626-009-0069-4), *Discrete Event Dynamic Systems* 20 (2010), 473-509.
5. B. Kim, J. Kim and J. Kim, [Counterexamples to conjectures on discriminatory processor sharing and generalized
   processor sharing systems](https://doi.org/10.1016/j.orl.2013.05.007), *Operations Research Letters* 41 (2013), 454-456.
6. B. Kim, [Monotonicity of the mean queue size in DPS systems](https://doi.org/10.1007/s11134-022-09779-2), *Queueing
   Systems* 100 (2022), 209-211.
7. M. Haviv and J. van der Wal, [Waiting times in queues with relative
   priorities](https://doi.org/10.1016/j.orl.2006.10.003), *Operations Research Letters* 35 (2007), 591-594.
8. J. Doncel, U. Ayesta, O. Brun and B. Prabhu, [A resource-sharing game with relative
   priorities](https://doi.org/10.1016/j.peva.2014.07.018), *Performance Evaluation* 79 (2014), 287-305.
9. A. Izagirre, I. M. Verloop and U. Ayesta, [Heavy-traffic analysis of a non-preemptive multi-class queue with relative
   priorities](https://doi.org/10.1017/S0269964814000278), *Probability in the Engineering and Informational Sciences* 29
   (2015), 153-180.
10. Z. He, [Ordered weights reduce stationary mean sojourn time in discriminatory processor
    sharing](https://worldresearchstate.com/research/papers/WRS-P012338/v/1/), preprint WRS-P012338, 24 December 2026.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite
this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
