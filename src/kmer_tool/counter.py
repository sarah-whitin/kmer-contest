import multiprocessing as mp
 
# this class is from https://pymotw.com/2/multiprocessing/mapreduce.html
class SimpleMapReduce(object):
    
    def __init__(self, map_func, reduce_func, num_workers=None):
        """
        map_func

          Function to map inputs to intermediate data. Takes as
          argument one input value and returns a tuple with the key
          and a value to be reduced.
        
        reduce_func

          Function to reduce partitioned version of intermediate data
          to final output. Takes as argument a key as produced by
          map_func and a sequence of the values associated with that
          key.
         
        num_workers

          The number of workers to create in the pool. Defaults to the
          number of CPUs available on the current host.
        """
        self.map_func = map_func
        self.reduce_func = reduce_func
        self.pool = multiprocessing.Pool(num_workers)
    
    def partition(self, mapped_values):
        """Organize the mapped values by their key.
        Returns an unsorted sequence of tuples with a key and a sequence of values.
        """
        partitioned_data = collections.defaultdict(list)
        for key, value in mapped_values:
            partitioned_data[key].append(value)
        return partitioned_data.items()
    
    def __call__(self, inputs, chunksize=1):
        """Process the inputs through the map and reduce functions given.
        
        inputs
          An iterable containing the input data to be processed.
        
        chunksize=1
          The portion of the input data to hand to each worker.  This
          can be used to tune performance during the mapping phase.
        """
        map_responses = self.pool.map(self.map_func, inputs, chunksize=chunksize)
        partitioned_data = self.partition(itertools.chain(*map_responses))
        reduced_values = self.pool.map(self.reduce_func, partitioned_data)
        return reduced_values
    
def baseCount(text: str, k: int) -> dict[str, int]:
    """Stolen from Cass
    """
    freqDic = {}

    # for every k-mer in the text, add to its count in the dictionary
    for i in range(len(text) - k + 1):
        pattern = text[i:i+k]

        if pattern not in freqDic:
            freqDic[pattern] = 1
        else:
            freqDic[pattern] += 1
    
    return freqDic

def count_kmers(text: str, k: int) -> dict[str, int]:
    """Count overlapping, case-sensitive k-mers in uppercase DNA text.

    Return only observed k-mers with positive integer counts. Return an empty
    dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
    Reverse complements are counted separately.
    """
    # d = 5 # number of divisions

    # # split text into d divisions with aditional k-1 nucs

    # with mp.Pool(d) as p:
    #     pass

    import operator
    # import glob

    # input_files = glob.glob('*.rst')
    
    mapper = SimpleMapReduce(text, baseCount)
    word_counts = mapper(text)
    word_counts.sort(key=operator.itemgetter(1))
    word_counts.reverse()
    
    print '\nTOP 20 WORDS BY FREQUENCY\n'
    top20 = word_counts[:20]
    longest = max(len(word) for word, count in top20)
    for word, count in top20:
        print '%-*s: %5s' % (longest+1, word, count)


