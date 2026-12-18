import multiprocessing as mp
import numpy as np # https://www.geeksforgeeks.org/python/python-lists-vs-numpy-arrays/
import pandas as pd
import math # imports = bulkier

class Counter: 

  def baseCount(self, text: str) -> dict:
    """Stolen from Cass
    also could look into using https://www.pythonmorsels.com/using-counter/ becuase it uses C lol
    """
    freqDic = {}

    # for every k-mer in the text, add to its count in the dictionary
    for i in range(len(text) - self.k + 1):
      pattern = text[i:i+self.k]
      if pattern not in freqDic:
        freqDic[pattern] = 1
      else:
        freqDic[pattern] += 1

    return freqDic

  def splitString(self, text: str, n: int) -> np.array:
    """
    This splits the genomes into substring, which eventually will have their k-mers counted for
    This should run in O(n), where n is the number of divisions
    """
    len = text.__len__()
    size = math.floor(len/n)
    if size < self.k: 
      n = 20 # change to 1 at end (and get rid of print statements) or sys.exit("Substring size smaller than k. Try changing number of Divisons")
      size = math.floor(len/n)
    extraSet = (len-n*size) >= self.k # dont actually know if there is ever a case of an extra set
    if extraSet:# if weird amount left over after dividing substring (basically modular arithmetic)
      substrings = np.empty((math.ceil(len/size)), dtype=f'U{(size+self.k-1)}') # but need to round up len/n, also had to google the f-string thing
    else:   # using numpy array instead of python list for less overhead & memory fragmentation
      substrings = np.empty((math.floor(len/size)), dtype=f'U{(size+self.k-1)}')
    
    i, c = 0, 0
    while i+size <= len:
      substrings[c] = text[i:(i+(size)+(self.k-1))]# grab substring as the divison plus k-1 (to account for remaining k-mers)
      c, i = c + 1, i + size # go to next
    if extraSet:
      substrings[c] = text[i:len-1]#then do whatever is left over

    return substrings

  def join(self, dicts) -> dict:
    merged = {}

    for dict in dicts:
      for kmer, count in dict.items(): # asked ecosia AI how to set up this for statement
        merged[kmer] = merged.get(kmer, 0) + count # like what bea did

    return merged

  def __init__(self, k = 0):
    self.k = k
  
  def setK(self, k):
    self.k = k
    
def count_kmers(text: str, k:int) -> dict[str, int]:
  """Count overlapping, case-sensitive k-mers in uppercase DNA text.

  Return only observed k-mers with positive integer counts. Return an empty
  dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
  Reverse complements are counted separately.
  """
    
  counter = Counter()
  counter.setK(k)
  d = math.ceil(text.__len__() / 45) # change to 45 number of divisions, need to do more thinking on why this is this
  inputArray = counter.splitString(text=text, n=d) # split text into d divisions with aditional k-1 nucs

  with mp.Pool(processes=d) as p: # hopefully there is enough cpus lmao
    results = list(p.map(counter.baseCount, inputArray))

  return counter.join(results) # this is where pandas comes so in handy idk the theoretical runtime of this tho


# if __name__ == "__main__":
#   text = "GCGCGATCGCGCGATCA"
#   k = 3
#   print(count_kmers(text, k))
#   print("correct answer is {'GCG': 4, 'CGC': 3, 'CGA': 2, 'GAT': 2, 'ATC': 2, 'TCG': 1, 'TCA': 1}")
#   # test when text length = 4