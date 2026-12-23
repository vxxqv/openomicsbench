"""Small, deterministic software checks. No biological sequences or patient data."""

from __future__ import annotations


def cases() -> list[dict]:
    """Each case supplies a reference and two deliberately imperfect result tables."""
    catalog = []

    def add(family, key, title, question, reference, a, b):
        catalog.append(dict(family=family, id=key, title=title, question=question,
                            reference=reference, A=a, B=b))

    def labels(values):
        return [[f"read{i:02}", x] for i, x in enumerate(values.replace(" ", ""), 1)]

    for key, title, question, truth, a, b in [
        ("balanced", "Balanced community", "Which classes are confused despite similar overall accuracy?",
         "AAAA BBBB CCCC DDDD", "AAAB BBBA CCCD DDDC", "AAAA BBBB CCDD DDCC"),
        ("rare", "Rare class dropout", "What happens when a method misses both rare classes?",
         "AAAAAAAAAAAA BBBB CC D", "AAAAAAAAAAAA BBBB AA A", "AAAAAAAAAABB BBBA CC D"),
        ("unknown", "Unassigned reads", "Does assigning every read invent confident-looking calls?",
         "AAAA BBBB CCCC ????", "AAAA BBBB CCCC ABCD", "AAA? BBB? CCCC ????"),
        ("swap", "Label swap", "Can perfect proportions hide wrong read assignments?",
         "AAAA BBBB CCCC", "BBBB AAAA CCCC", "AAAB BBBC CCCC"),
        ("contamination", "Extra class", "How much mass lands on a label absent from the reference?",
         "AAAAAA BBBB CC", "AAAAAX BBBX CX", "AAAABB BBBB CC"),
    ]:
        add("taxonomy", "tax-" + key, title, question, labels(truth), labels(a), labels(b))

    def intervals(entries):
        return [[f"mock{chrom}", start, end] for chrom, start, end in entries]

    for key, title, question, truth, a, b in [
        ("shift", "Shifted boundaries", "How far can boundaries move before a match disappears?",
         [(1,100,200),(1,400,500),(2,100,200)], [(1,120,220),(1,440,540),(2,150,250)],
         [(1,100,200),(1,400,500)]),
        ("split", "Split calls", "Can two fragments both claim credit for one interval?",
         [(1,20,120),(1,200,300)], [(1,20,70),(1,70,120),(1,200,300)], [(1,20,115),(1,210,295)]),
        ("merge", "Merged neighbours", "What does one broad prediction miss?",
         [(1,10,100),(1,110,200),(1,350,440)], [(1,10,200),(1,350,440)],
         [(1,15,95),(1,105,205),(1,360,430),(1,600,620)]),
        ("edges", "Touching edges", "Do half-open intervals that touch count as overlap?",
         [(1,0,40),(1,100,180),(2,40,80)], [(1,40,60),(1,99,180),(2,0,40)],
         [(1,0,30),(1,100,175),(2,40,80)]),
        ("chrom", "Chromosome mix-up", "Can identical coordinates on another contig earn credit?",
         [(1,40,80),(2,100,160),(3,30,90)], [(2,40,80),(1,100,160),(3,30,90)],
         [(1,40,80),(2,105,165),(3,120,140)]),
    ]:
        add("peaks", "peak-" + key, title, question, *map(intervals, (truth, a, b)))

    for key, title, question, truth, a, b in [
        ("scale", "Library scale", "Do estimates preserve the absolute scale?",
         [1,2,4,8,16,32,64,128], [2,4,8,16,32,64,128,256], [0,3,5,7,15,34,62,129]),
        ("floor", "Low signal dropout", "Which low signals vanish below the measurement floor?",
         [0,0,1,1,2,3,6,10,20], [0,0,0,0,0,0,6,10,20], [1,0,1,1,2,4,6,11,19]),
        ("saturation", "Signal saturation", "Does clipping change the ranking of methods across error measures?",
         [1,5,10,20,40,80,160,320], [1,5,10,20,40,80,100,100], [2,6,8,22,45,75,175,290]),
    ]:
        def features(values):
            return [[f"gene{i:02}", value] for i, value in enumerate(values, 1)]
        add("expression", "expr-" + key, title, question, *map(features, (truth, a, b)))

    for key, title, question, truth, a, b in [
        ("rare", "Minor cell fraction", "Can a low mean error hide a missing component?",
         [[80,18,2],[60,36,4],[50,42,8]], [[82,18,0],[64,36,0],[58,42,0]], [[77,20,3],[63,32,5],[46,47,7]]),
        ("pure", "Pure controls", "How much signal leaks into absent components?",
         [[100,0,0],[0,100,0],[0,0,100]], [[90,5,5],[5,90,5],[5,5,90]], [[100,0,0],[0,100,0],[15,0,85]]),
        ("gradient", "Mixture gradient", "Do estimates collapse toward the average mixture?",
         [[10,80,10],[30,60,10],[50,40,10],[70,20,10]],
         [[40,50,10]]*4, [[12,78,10],[33,56,11],[48,41,11],[68,24,8]]),
    ]:
        def fractions(samples):
            return [[f"sample{i}", label, n / 100] for i, sample in enumerate(samples, 1)
                    for label, n in zip("ABC", sample, strict=True)]
        add("mixture", "mix-" + key, title, question, *map(fractions, (truth, a, b)))
    return catalog
