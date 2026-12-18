import multiprocessing as mp
import numpy as np # https://www.geeksforgeeks.org/python/python-lists-vs-numpy-arrays/
import pandas as pd
import math
import sys # I know all these imports make this bulkier

class Counter: 

  def baseCount(self, text: str) -> pd.DataFrame:
    """Stolen from Cass - updated to return df instead of dict, need to investigate differences
    blank df - 132 bytes, but will be easier to do math on later i think??
    blank dict - 64 bytes
    """
    freqDF = pd.DataFrame(columns=(["kmer", "count"]))

    # for every k-mer in the text, add to its count in the dictionary
    for i in range(len(text) - self.k + 1):
        pattern = text[i:i+self.k]
        
        # wondering if checking & updating during check is faster
        if pattern not in list(freqDF["kmer"]):
          freqDF.loc[len(freqDF)] = [pattern, 1] # make new row
        else:
          freqDF.loc[freqDF.kmer == pattern, "count"] += 1 # update row
      
    print(f"using division on {text} we get \n{freqDF}")

    return freqDF

  def splitString(self, text: str, n: int) -> np.array:
    """
    This splits the genomes into substring, which eventually will have their k-mers counted for
    This should run in O(n), where n is the number of divisions
    """
    len = text.__len__()
    size = math.floor(len/n)
    if size < self.k: 
      sys.exit("Substring size smaller than k. Try changing number of Divisons")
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

    print(f"division is {substrings}")
    return substrings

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
  d = 3 # number of divisions
  inputArray = counter.splitString(text=text, n=d) # split text into d divisions with aditional k-1 nucs

  with mp.Pool(processes=d) as p: # hopefully there is enough cpus lmao
    results = p.map(counter.baseCount, inputArray)

  print(results)
  return list(results)


if __name__ == "__main__":
  text = "GCGCGATCGCGCGATCA"
  k = 3
  count_kmers(text, k)
  print("correct answer is {'GCG': 4, 'CGC': 3, 'CGA': 2, 'GAT': 2, 'ATC': 2, 'TCG': 1, 'TCA': 1}")
  # test when text length = 4