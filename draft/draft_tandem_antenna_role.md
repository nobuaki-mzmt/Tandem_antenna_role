---
title: "**Antenna plays a buffer role in tandem movement cohesion across
  termite lineages.**"
---

**Nobuaki Mizumoto<sup>1,2,3\*</sup>, Thomas Bourguignon<sup>2</sup>,
Samuel Reiter<sup>3</sup>**

1\. Department of Entomology & Plant Pathology, Auburn University,
Auburn, AL, 36849, USA

2\. Evolutionary Genomics Unit, Okinawa Institute of Science &
Technology Graduate University, Onna-son, Okinawa, 904-0495 Japan

3\. Computational Neuroethology Unit, Okinawa Institute of Science &
Technology Graduate University, Onna-son, Okinawa, 904-0495 Japan

\*: Correspondence: <nzm0095@auburn.edu>

ORCID: NM: 0000-0002-6731-8684

**Abstract**

How do animals coordinate their motion to migrate like a single
organism? The traditional models of collective motion assume
vision-based interactions, as in bird flocks or fish schools. On the
other hand, blind animals often rely on tactile communications, where
individuals maintain physical contact during movement coordination.
However, such mechanisms may be vulnerable to accidental separation.
Here we study termite tandem running and investigate how they use
appendages to maintain stable pair movements. During tandem, male
followers use both palps and antennae to maintain physical contact with
the female leader. Our posture tracking analysis revealed that termites
aim to keep the distance in a palp distance by dynamically changing the
antenna uses. Males stabilize their antennae to attach the partner when
their palps have contact. On the other hand, when palps lost contact
with females, males started swinging antennae while catching up. Our
antennae removal experiments showed that antenna swinging contributes to
pair maintenance, and males compensate for lacking one antenna by
further swinging the remaining one. Finally, our comparative analysis
suggests similar antenna movement dynamics exist across termite
lineages. These findings highlight that an intricate balance of sensory
inputs maintains simple leader-follower movement by physically contacted
agents.

**Introduction**

When a group of animals travel together through the environments, they
coordinate their movements to maintain cohesion through social
communication (refs). This coordinated collective motion can be observed
from a variety of taxes, not only 3d movements by fish schools and bird
flocks (refs) but also terrestrial animals, including insects and humans
(refs). Even if the group size is large, social interactions can be
pairwise and usually happen between closest neighbors (refs), where
individuals modify their own speed and heading directions according to
the distance and relative orientations of partners (refs). Models of
collective behavior show that local interactions between neighbors
enable group to coordinate their motion while migrations (refs).
However, such systems explicitly or implicitly assume visual
communications, and thus little is known about movement coordination
based on other communication channels. In this study, we quantitatively
describe movement coordination based on physical communication, often
observed in blind arthropods.

One of the modes of collective motion of terrestrial animals is
alignment in a line (ref), often described as a processionary (e.g.,
caterpillars), queuing (e.g., lobster), and tandem running (e.g., ants
and termites). These systems do not use visual information for movement
coordination (refs). Many of them do not even use long-range chemical
signals for movement coordination (refs) and thus heavily rely only on
physical contact during movement coordination. These physical contacts
also could not be very rigid, like swarm robotics with slippers (ref) or
people walking hand in hand. Instead, individuals keep actively
“touching” each other to indicate their physical presence. Thus, species
that move in line often have long appendages in their body (). Such
systems can work as long as they can continue physical contact with
othersm simultaneously. However, relying only on physical contacts is
vulnerable to the accidental lost of the contacts. Thus, they need to
develop a behavioral mechanism that mitigates the fluctuation of
distances between individuals while moving totherher.

Mating pairs of termites show a characteristics movement coordination
behavior, called tandem running. During the mating seasons, a paired
female and a male explore the environment together to search for a
suitable nest site for colony foundation. In many species, females play
leaders while males follow their partners. Tandem communication is
heavily based on tactile communication. They do not by visual cues for
tandem runs. Females often have sex pheromones attracting males, but
their use of it is limited during movement coordination, evidenced by
the fact that male-male tandems function as well as female-male tandem.
Pheromones are mainly used when a pair completely loses the partner; the
leader female pauses to wait for followers probably by emitting sex
pheromones, while male followers engage in a restricted search (refs).
Physical communication is achieved by two types of appendages, where
followers touch leaders’ abdomens with their antennae and maxillary
pulp. These two appendages are different in length, with antenna being
longer than palp. So these two could have different functions while
maintaining movement coordinations.

In this study, we investigate the role of antenna for termite movement
coordination. Termites are expected to switch different following
tactics based on the distance to the partner, tactile:short, chemical:
intermediate, and random search: long distances. We predicted that those
different following behavior is reflected in antenna movements of
followers. Using the deep leaning automated posture tracking, we
qualified the antenna movement of a termite Reticulitermes speratus. To
further investigate the role of antenna, we observed the tandem runs of
termites with antenna removed. Finally, we compared the results with
other termites lineage, Coptotermes formosanus and Hosotermopsis
sjostedti, which have different seed pheromones communications from R.
speratus. Our results suggest that antenna plays a buffet role to
prevent separation and assist stable tandem coordination.

**Methods**

*Tandem observations*

Alates of *Reticulitermes speratus* were collected with a piece of
nesting wood from 5 colonies in Fukui and Ishikawa prefectures in 2022
(455, 456, 458, 459, 460) and from 3 colonies (C = KK23-039, F =
KK23-037?, G = KK23-035) in Hyogo prefecture in 2023, just before the
swarming season. All nesting wood pieces were maintained at 22 °C until
experiments. Before each experiment, we transferred nests to a room at
27°C, which promoted alates to emerge and fly. Alates were then
collected, separated by sex, and color-marked with one dot of paint
(PX-20; Mitsubishi) on the abdomen to distinguish sex identities. These
termites were isolated individually more than 30 min before the
experiments. We used individuals who shed their wings by themselves
within 12 hours.

We introduced either a female-male pair, single female, or single male
into the experimental arena. The experimental arenas consist of a petri
dish (φ = 55 mm) covered with a layer of moistened plaster that was
polished before each trial. We recorded termite movements in the arena
for 15 minutes using a video camera (HC-X1500-K, Panasonic) with a
resolution of 3840x2160 pix at 59.96 frames per second. In total, we
obtained the videos of 20 females, 20 males (455x5, 458x5, 459x5,
460x5), and 21 female-male pairs (455x5, 458x5, 459x5, 460x5 + 456x1).
All the videos were cropped to 2000x2000 pix to only include the arena
in the frame before the video analysis.

*Posture tracking*

All videos were analyzed using SLEAP v 1.4.0 (ref) to estimate the
movement of body parts of each individual. We used a 17-node skeleton:
antenna tips (LR), antenna middle (LR), antenna base (LR), head (middle
of mouth parts), head-pronotum boundary, pronotum-mesonotum boundary,
metanotum-abdomen boundary, abdomen-tip, fore legs (LR), mid legs (LR),
and the hind legs (LR). We labeled 354 individuals from 45 videos for
training. We trained a U-Net-based model with a multi-animal top-down
approach, with a receptive field size of 76 pixels for the centroid and
1556 pixels for the centered instance, on Nvidia GeForce RTX 4090, where
augmentation is done by rotating images from -180 to 180 degrees. The
mean Average Precision (mAP) and mean Average Recall (mAR) of this model
were 0.687 and 0.766, respectively. While tracking after the inference,
we used the instance similarity method with the greedy matching method.
All pose estimation data were converted to HDF5 files for further
analysis.

*Data analysis*

We used Python to format all HDF5 files for further analysis and
converted them into Feather files for analysis in R (ref). We employed a
linear interpolation method to address missing values in the dataset
after downsampling data into 30 frames per second (FPS). After scaling
all data from pixels to mm (2000 pixels = arena size), we used a median
filter with a kernel size of 5 to reduce noise.

Using these formatted datasets, we obtained measurements relating to
termite movements. First, we obtained the angles of antennae as angles
between two vectors: antenna base-antenna tip and pronotum-head (Fig.
S1). We estimated the antennae movement as the change of this angle
between successive frames. The autocorrelation obtained for this
antennae movement decayed rapidly and became negative with lag of 1
(Fig. S1). Thus, we analyzed antenna movement by sampling it at the rate
of 30 FPS. Second, as tandem running is maintained by male followers
contacting female leaders with their mouthparts, so we measured the
distance between head of males and abdomen of females (Fig. 1A). We used
this following distance as an indicator of tandem running . We
especially examined how the current following distance can predict the
future following distance. The autocorrelation function of the following
function decayed gradually and became near 0 with lag of 30 (= 1 second)
(Fig. S1). Thus, we investigated if the following distance became
smaller or larger in 1 second later, given the current following
distance. Third, we investigated the moving speed and acceleration of
termite bodies by focusing on the trajectories of pronotum. The speed
was obtained by calculating the distance displacements of pronotum,
while the acceleration was obtained by calculating the time difference
of speed. These measurements were obtained at 30 FPS.

Using the posture datasets, we estimated the antennae length by summing
up the distances from antennae base to antennae middle and distance from
antennae middle to antennae tip. The antennae length was measured for
every frame, and averaged for each individual. Then, we obtained the
average across individuals to obtain species-specific antennae length
value, which was 1.86 mm for *R. speratus* and 2.25 mm for *C.
formosanus*. We then measured the length of maxillary palp for follower
males for each videos, using a Python script (Mizumoto et al., 2024). We
estimated it as 0.47 mm for *R. speratus* and XX mm for *C. formosanus*.

*Antenna removal*

In order to further investigate how termite followers use antennae while
tandem running behavior, we cut the antennae of males and tested how
lacking antennae affects movement coordination. After color marking
individuals in the above process, we placed a dish with termites on an
ice pack to immobilize them. Under a stereomicroscope, the right antenna
was clipped off either at the base of the head (full cut) or at the
middle (half cut). As controls, we prepared termites that were
immobilized but did not receive antennae cut (control) and that received
both antennae being cut at the base of the head (no antennae). We
isolated each termite for 30 minutes after antenna removal. Then, we
introduced one treated male and an untreated female to the observational
arena to record their behavior as above. In total, we obtained videos of
17 no antennae (Cx6, Fx5, Gx6), 15 full cut (Cx5, Fx4, Gx6), 13 half cut
(Fx6, Gx7), and 18 control (Cx7, Fx5, Gx6). These videos were analyzed
using the same approach as above. Using SLEAP, we labeled 58 individuals
from 12 videos for training. We trained the model based on the model
developed above by resuming the training, where the mAP and mAR were
0.57 and 0.7, respectively.

*Interspecific comparison*

*Coptotermes formosanus*: Alates of *C. formosanus* were collected using
light traps during a dispersal flight in Okinawa, Japan, on May
22<sup>nd</sup>, 2022. Because *C. formosanus* shows synchronized flight
among colonies within the same area, it is presumed that alates
originated from multiple colonies. We used individuals who shed their
wings by themselves within 12 hours.

*Hodotermopsis sjostedti*: Alates of *H. sjostedti* were obtained in the
laboratory. The original colony was collected at Yakushima Island,
Kagoshima prefecture in when?, 2023. The colony included nymphs. The
colony was maintained in the laboratory. In July, we confirmed that
these nymphs are differentiated into alates. The plastic containers with
nests were moved into 27°C and alates fly to come out of the nests. We
used individuals that shed their wings by themselves within 12 h.

On the other hand, for C. formosanus and H. sjostedti, we used the
experimental arenas made of larger dish (φ = 90 mm). We obtained the
videos of XX pairs for C. formosanus, while YY pairs for H. sjostedti.

**Results**

*Anatomy of tandem running in relation to appendages*

Our posture tracking shows that termites adjust behaviors and
inter-individual distances based on the appendage contacts between
leaders and followers. While pairs are in the distance within antenna
length and thus in physical contacts, they kept distance around the palp
lengths (median inter-individual distance = mean palp length = 0.47mm),
where 50% of data comes between 0.32 to 0.77mm (Fig. 1B). When the
distance is closer than palp length, the pair tended to get apart (a in
Fig. 1B), while they approached each other when they lost contact with
palps (b in Fig. 1B). This dynamics is achieved by their speed control.
When the palp is in contact, movement speed of the pair is slower and
leader sped up and follower slowed down (Figure 1C). On the other hand,
tandem running pairs moved in the maximum speed when the palps lost
contact but still the partner is within the range of the antenna. Once
they lost contact with the palps, males sped up to catch up with the
female and females slow down. This speed regulation is stronger in males
than females, indicating males more actively adjust their movement to
coordinate motion with females. These observations are consistent with
previous studies on descriptive observations (ref) or only focusing on
the body centers for tracking (refs). However, we quantitatively showed
that termites movement coordination is clearly regulated by tactile
communications, based on the touching ranges of their appendages.

Interestingly, the pair can tend to get closer even if they lost
physical contact with each other within some distance (c in Fig. 1B).
Among 2491 events they got separated more than antenna distances, a pair
came back to the range of antennal distance within 1 sec in 92.5% of
events. Similarly, a pair was within the two antennal distance (3.69 mm)
in 91.6% of events. This is due to their movement coordination, where
male speeds exceeds female speeds once they lost the antennal contacts
(Fig 1C), which is known as efficient reunion strategy (refs). However,
once they were further separated, they got lost and interactions became
stochastic (d in Fig. 1B). Our analysis between maximum separated
distance and time required reunion revealed that there were two
different types of separation events. When the separated distance was
short, required time is sensitive to the separated distance, reflecting
a short term catching up process. On the other hand, once they separated
more than the distance, this relationship is relaxed, reflecting the
long-term searching processes. The threshold is relatively small (2.6mm)
and this indicates that termites do not use distance communication
methods (e.g., vision or olfactory) during tandem running process.

<img src="media/image1.png" style="width:5.90551in;height:4.64311in" />

> **Figure 1.** Description of tandem run by *R. speratus* in relation
> to appendage lengths. (A) Posture tracking of tandem running pair
> using SLEAP (Pereira et al., 2022). (B) The probability that
> leader-follower distance becomes shorter one second later. Shaded
> regions indicate mean ± s.d. Dashed horizontal line indicates 0.5,
> above, which means the distance tends to get shorter one second later.
> The histogram shows the number of data points. (C) Termite movement
> speeds relative to the leader-follower distance. Lines and shaded
> areas indicate GAM plot with 95% confidence intervals. (D)
> Relationship between separation duration and maximum separated
> distance. Separation is defined when the leader-follower distance is
> larger than antenna length. Blue lines indicate LMM regressions.

*Antenna use during tandem runs*

Antenna movement patterns were clearly associated with different phrases
of tandem running. Before pairing with a mating partner, both females
and males actively move to look for a mating partner (Fig. 2A) (refs).
During this phase, both females and males move their antennae while
sensing the environments, where males move their antennae more than
females (LMM, χ<sup>2</sup><sub>1</sub> = 4.31, *P* = 0.037, *d* = 0.59,
Fig. 2CD). During tandem runs, females move their antennae to sense the
environments as leader females search for potential nest sites (Fig.
2BC). On the other hand, male followers dynamically change their
antennae movements. Males often stabilize their antennae with lower
angles by touching leaders’ body side (Fig. 1AB, Fig. 2C). This was
prominent while tandem pair was within the distance of palp length, and
thus followers can physically contact with leaders with two types of
appendages (palps and antennae) (Fig. 2D). Once they lost contact with
palps, male followers begin to move antennae, where antennae movements
were larger (stat, Fig. 2BD). When termites lost physical contact at all
(distance between pair is larger than antennae length), males move their
antennae as in searching for a partner before pairing (Fig), while
waiting females slow down the antennae movements (Fig).

<img src="media/image2.png" style="width:6.04927in;height:4.28819in" />

> **Figure 2.** Antennae movement during tandem pairing in *R.
> speratus*. (A) Behavioral phases of tandem pairing. Before females and
> males encounter, both sexes actively move to search for a mating
> partner. Once they encountered, female leaders look for a nest site,
> while males follow females. When they separated, males engage in local
> intensive search, while females pause to wait for partners. (B)
> Antennae movement in relation to female-male distances. Shaded regions
> indicate mean ± s.d. (C) The relative position of antennae tips. Red
> circle indicates the position of head tip, while black circles
> indicate positions of antenna bases. (D) Comparison of mean antennae
> movements between sexes and across tandem pairing status.

*Compensation for antenna loss*

<img src="media/image3.png" style="width:4.70278in;height:4.28819in" />

*Interspecies variation*

**Discussion**

1.  Summary of the results. The role of antenna. Compensation when
    termites loss antenna. Range of sex pheromones is very small in
    termites. Nevertheless, it can be enough to improve movement
    coordination. Important of integrating multiple communication
    channels for blind animals.

2.  Thigmotaxis

3.  Proximate causes of the diversity of tandem stability. R speratus
    was more stable than other these two species. Evolution of movement
    coordination.

4.  Comparison with the results of ants? Is there any study in ants?
    Other blind animals?

5.  Comparing with other communication channels.

6.  In conclusion, tandem run looks easy teamwork.

Our results highlight similarities and differences between visual-based
movement coordination and tactile-based tandem coordination. For
example, a classic model of collective motion is the zone model, where
agents interact with neighbors differently based on distance,
attraction, alignment, and repulsion. This requires the estimation of
pairwise distances between neighboring individuals based on the visual
cues. Termites do not use visions for communications; however, we found
that they do have multiple regions for communications.

One difference is not based on distance in a quantitative way, but here
more like 0/1 inputs if they could touch or not with different
appendges. Such system could contribute to development of models
requiring low sensory inputs.

**Acknowledgment**

Aoi Mizumoto

Kensei Kikuchi

Taisuke Kanao

Nakazono

Member of the computational neurology unit at OIST

**References**
