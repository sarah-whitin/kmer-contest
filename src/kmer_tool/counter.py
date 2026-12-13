import multiprocessing as mp
import numpy as np # https://www.geeksforgeeks.org/python/python-lists-vs-numpy-arrays/
import math
import sys # I know all these imports make this bulkier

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
    
  print(f"using division {text} we get \n{freqDic}")

  return freqDic

def splitString(text: str, k: int, n: int) -> np.array:
  """
  This splits the genomes into substring, which eventually will have their k-mers counted for
  This should run in O(n), where n is the number of divisions
  """
  len = text.__len__()
  size = math.floor(len/n)
  if size < k: 
    sys.exit("Substring size smaller than k. Try changing number of Divisons")
  extraSet = (len-n*size) >= k # dont actually know if there is ever a case of an extra set
  if extraSet:# if weird amount left over after dividing substring (basically modular arithmetic)
    substrings = np.empty((math.ceil(len/size)), dtype=f'U{(size+k-1)}') # but need to round up len/n, also had to google the f-string thing
  else:   # using numpy array instead of python list for less overhead & memory fragmentation
    substrings = np.empty((math.floor(len/size)), dtype=f'U{(size+k-1)}')
  
  i, c = 0, 0
  while i+size <= len:
    substrings[c] = text[i:(i+(size)+(k-1))]# grab substring as the divison plus k-1 (to account for remaining k-mers)
    c, i = c + 1, i + size # go to next
  if extraSet:
    substrings[c] = text[i:len-1]#then do whatever is left over

  print(f"division is {substrings}")
  return substrings
  
def count_kmers(text: str, k: int) -> dict[str, int]:
  """Count overlapping, case-sensitive k-mers in uppercase DNA text.

  Return only observed k-mers with positive integer counts. Return an empty
  dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
  Reverse complements are counted separately.
  """
  d = 3 # number of divisions
  inputArray = splitString(text=text, k=k, n=d)
  # # split text into d divisions with aditional k-1 nucs

  with mp.Pool(d) as p:
    p.map_async(baseCount(text, k), inputArray)


if __name__ == "__main__":
  text = "GCGCGATCGCGCGATCA"
  k = 3
  print(f"correct answer is \n{baseCount(text, k)}")
  print()
  print(count_kmers(text, k))
  # test when text length = 4