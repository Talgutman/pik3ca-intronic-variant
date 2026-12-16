import numpy as np
from numpy import ndarray


class Alphabet_seq_enc():
    """
    One-hot and integer representation of a sequence of symbols over an arbitrary alphabet.

    This class implements the representation, encoding and decoding to and from
    the representation, respectively, and functions to prepare an input to both
    1D and 2D convolutional layers in either one-hot or integer representation.
    """
    def __init__(self, alphabet: str = 'ACGT', start_from: int = 0) -> None:
        """
        alphabet - a string that defines the alphabet characters.
        For example, for RNA sequence, set alphabet='ACGU'.

        The integer encoding starts from the value start_from. For example,
        for alphabet='ACGT', the characters are integer encoded as start_from, start_from+1,
        start_from+2, and start_from+3, respectively.
        """
        self.alphabet = alphabet
        self.alphabet_size = len(alphabet)

        # integer encoded table
        self.int_enc_tbl = {s: float(i) for i, s in enumerate(alphabet, start=start_from)}

        # one-hot encoded table
        self.onehot_enc_tbl = {s: np.eye(self.alphabet_size)[int(i) - start_from] for s, i in self.int_enc_tbl.items()}

        # integer decoded table
        self.int_dec_tbl = {i: s for s, i in self.int_enc_tbl.items()}

        # one-hot decoded table
        self.onehot_dec_tbl = {tuple(i): s for s, i in self.onehot_enc_tbl.items()}
    
    def __repr__(self) -> str:
        return f"Alphabet_seq_enc({self.alphabet})"
    
    def __str__(self):
        return f"Encoder and decoder representation of alphabet {self.alphabet}\n"
    
    def __len__(self) -> int:
        return self.alphabet_size
    
    def show_tables(self) -> None:
        print(f"\nOne hot encoded table:")
        for k,v in self.onehot_enc_tbl.items():
            print(f"{k}: {v}")
            
        print(f"\nOne hot decoded table:")
        for k,v in self.onehot_dec_tbl.items():
            print(f"{k}: {v}")
            
        print(f"\nInteger encoded table:")
        for k,v in self.int_enc_tbl.items():
            print(f"{k}: {v}")
            
        print(f"\nInteger decoded table:")
        for k,v in self.int_dec_tbl.items():
            print(f"{k}: {v}")

    def one_hot_enc_seq(self, seq: str) -> ndarray:
        """
        This function one-hot encodes a sequence. Given a sequence of size n
        over the alphabet, its one-hot encoded sequence is of size nXself.alphabet_size,
        i.e. it contains n rows, each encodes a nucleotide with self.alphabet_size digits
        (that are all zeros except of one that is equal to 1)

        seqs - an NT sequences in alphabe self.alphabet
        """
        encoded = np.zeros((len(seq), self.alphabet_size), dtype=float)
        for j, s in enumerate(seq):
            encoded[j, :] = self.onehot_enc_tbl[s]
        
        return encoded

    def one_hot_enc_seqs(self, seqs: list) -> list:
        """
        This function one-hot encodes a list of sequences. Given a sequence of size n
        over the alphabet, its one-hot encoded sequence is of size nXself.alphabet_size,
        i.e. it contains n rows, each encodes a nucleotide with self.alphabet_size digits
        (that are all zeros except of one that is equal to 1)

        seqs - a list of NT sequences in alphabet self.alphabet
        """
        return [self.one_hot_enc_seq(seq) for seq in seqs]

    def one_hot_dec_seq(self, seq: list) -> str:
        """
        This function decodes a one-hot encoded sequence.  Given a sequence of size n
        over the alphabet, its integer encoded sequence is of size (1,n)
        """
        return ''.join([self.onehot_dec_tbl[tuple(l)] for l in seq])
    
    def one_hot_dec_seqs(self, seqs: list) -> list:
        """
        This function decodes a list of one-hot encoded sequences.  Given a sequence of size n
        over the alphabet, its integer encoded sequence is of size (1,n)
        """
        return [self.one_hot_dec_seq(seq) for seq in seqs]
    
    def int_enc_seq(self, seq: str) -> list:
        """
        This function integer encodes a sequence.
        """
        return [self.int_enc_tbl[s] for s in seq]
    
    def int_enc_seqs(self, seqs: list) -> list:
        """
        This function integer encodes a list of sequences.
        """
        return [self.int_enc_seq(seq) for seq in seqs]

    def int_dec_seq(self, seq: list) -> str:
        """
        This function decodes a sequence given in integer representation.
        """
        return ''.join([self.int_dec_tbl[l] for l in seq])
    
    def int_dec_seqs(self, seqs: list) -> list:
        """
        This function decodes a list of sequences in integer representation.
        """
        return [self.int_dec_seq(seq) for seq in seqs]
    
    def get_onehot_pos(self, onehot_seq: list, pos: int) -> str:
        """
        Given a sequence in one-hot representation, the function returns the alphabet
        character in position pos.
        """
        try:
            return self.onehot_dec_tbl[tuple(onehot_seq[pos])]
        except IndexError as err:
            print(f"pos={pos} out of range.\n{err}\n")
            return ''
            
    def get_onehot_positions(self, onehot_seq: list, positions: tuple) -> str:
        """
        Given a sequence in one-hot representation, the function returns the alphabet
        character in position pos.
        """
        return "".join([self.get_onehot_pos(onehot_seq, k) for k in range(*positions)])
    
    def get_int_pos(self, int_seq: list, pos: int) -> str:
        """
        Given a sequence in int representation, the function returns the alphabet
        character in position pos.
        """
        try:
            return self.int_dec_tbl[int_seq[pos]]
        except IndexError as err:
            print(f"pos={pos} out of range.\n{err}\n")
        
    def get_int_positions(self, int_seq: list, positions: tuple) -> str:
        """
        Given a sequence in int representations, the function returns the alphabet
        characters from position positions[0] to position positions[1]-1.

        """
        return "".join([self.get_int_pos(int_seq, k) for k in range(*positions)])

    def show_seq_and_onehot(self, seq: str, onehot: list, dirc: str = 'V') -> None:
        """
        This function shows the sequence and the onehot encoded data side-by-side.

        If dict=='V', then and output example is:

        A : [1. 0. 0. 0.]
        T : [0. 0. 0. 1.]
        G : [0. 0. 1. 0.]
        G : [0. 0. 1. 0.]
        C : [0. 1. 0. 0.]
        G : [0. 0. 1. 0.]
        A : [1. 0. 0. 0.]
        G : [0. 0. 1. 0.]
        C : [0. 1. 0. 0.]
        T : [0. 0. 0. 1.]

        otherwise:

         A  T  G  G  C  G  A  G  C  T
       [[1. 0. 0. 0. 0. 0. 1. 0. 0. 0.]
        [0. 0. 0. 0. 1. 0. 0. 0. 1. 0.]
        [0. 0. 1. 1. 0. 1. 0. 1. 0. 0.]
        [0. 1. 0. 0. 0. 0. 0. 0. 0. 1.]]

        """
        if dirc == 'V':
            for i, s in enumerate(list(seq)):
                print(f"{s} : {onehot[i,:]}")
        else:
            print(f'''  {"  ".join(seq)}\n{onehot.T}''')

    def NT_seqs_to_conv2d_in(self, seqs: list) -> ndarray:
        """
        This function converts a list of NT sequences to a one-hot encoded
        input of a 2D convolutional layer.

        Given a list of m NT sequences of length n NTs each, the output numpy array
        is of size (m,self.alphabet_size,n,1).
        """
        try: 
            # convert each sequence to a one-hot representation
            one_enc = self.one_hot_enc_seqs(seqs)
            out = np.zeros([len(seqs), self.alphabet_size, len(seqs[0])], dtype=float)
            # transpose so each sequence in its one-hot encoded format has 
            # a size of self.alphabet_sizeX<sequence length>
            for i, s in enumerate(one_enc):
                out[i, :, :] = s.T

            return np.expand_dims(out, axis=3)  # expand to a 4 dimension
                
        except ValueError as err:
            print(f"\nError: all input sequences must have the same length:\n{err}\n")
            raise
            #return None

    def NT_seqs_to_conv1d_in(self, seqs: list) -> ndarray:
        """
        This function converts a list of NT sequences to a one-hot encoded
        input of a 1D convolutional layer. Here the self.alphabet_size binaries in each one-hot
        encoded nucleotide are considered as channel inputs to the 1D convolutional layer.

        Given a list of m NT sequences of length n NTs each, the output numpy array
        is of size (m,n,self.alphabet_size).
        """
        try:
            return np.array(self.one_hot_enc_seqs(seqs), dtype=float)
        except ValueError as err:
            print(f"\nError: all input sequences must have the same length:\n{err}\n")
            raise
            #return None

    def NT_seqs_to_conv1d_int_in(self, seqs: list) -> ndarray:
        """
        This function converts a list of NT sequences to an integer encoded
        input of a 1D convolutional layer.

        Given a list of m NT sequences of length n NTs each, the output numpy array
        is of size (m,n,1).
        """
        try:
            # converts each sequence to integer representation
            out = np.array(self.int_enc_seqs(seqs))
            return np.expand_dims(out, axis=2)  # expand to a 3 dimension
        except ValueError as err:
            print(f"\nError: all input sequences must have the same length:\n{err}\n")
            raiseAl
            #return None
    
    
'''
This class inherent Alphabet_seq_enc() and adds support for a non-alphabet character.
'''
class Alphabet_N_seq_enc(Alphabet_seq_enc):
    """
    Data to be encoded contains characters from an alphabet and in addition
    a non-alphabet character that is encoded as [x, ..., x], for a given x.
    """
    def __init__(self, alphabet: str = 'ACGT', non_char: str = 'N', non_char_val: float = 0.0) -> None:
        """
        alphabet - a string that defines the alphabet characters.
        For example, for RNA sequence, set alphabet='ACGU'.
        The integer encoding is: 1 for the first character, 2 for the second character, etc.
        The one-hot encoding is: [1,0,0,..,0] for the first character,
        [0,1,0,..,0] for the second character, etc.
        
        non_char - a character that may appear in the sequence to be encoded
        but is considered as a non-alphabet character, and thus is one-hot encoded
        as [non_char_val,...,non_char_val] and integer encoded as non_char_val.
        """
        self.alphabet = alphabet
        self.alphabet_size = len(alphabet)
        self.non_char = non_char
        # integer encoded table 
        self.int_enc_tbl = {**{self.non_char: non_char_val}, **{s: float(i) for i, s in enumerate(alphabet, start=1)}}
        # one-hot encoded table
        self.onehot_enc_tbl = {**{self.non_char:  non_char_val * np.ones(self.alphabet_size)},
                               **{s: np.eye(self.alphabet_size)[int(i) - 1] \
                                  for s, i in self.int_enc_tbl.items() if s != self.non_char}}
        # integer decoded table 
        self.int_dec_tbl = {i: s for s, i in self.int_enc_tbl.items()}
        # one-hot decoded table
        self.onehot_dec_tbl = {tuple(i): s for s, i in self.onehot_enc_tbl.items()}

    def one_hot_enc_seq(self, seq: str) -> ndarray:
        """
        This function one-hot encodes a sequence. Given a sequence of size n
        over the alphabet, its one-hot encoded sequence is of size nXself.alphabet_size,
        i.e. it contains n rows, each encodes a nucleotide with self.alphabet_size digits
        (that are all zeros except of one that is equal to 1)

        seqs - an NT sequences in alphabe self.alphabet
        """
        encoded = np.zeros((len(seq), self.alphabet_size), dtype=float)

        # Instead of the below, can do:
        # 1. Replace all non-alphabet characters (other than self.non_char) with self.non_char:
        #    updated_seq = re.sub(f"[^{'|'.join(list(self.alphabet) + [self.non_char])}]", self.non_char, seq)
        # 2. Same as below, but without the try (and removing the except section).
        
        for j, s in enumerate(seq):
            try:
                encoded[j, :] = self.onehot_enc_tbl[s]
            except KeyError:
                # we give it the non_char_val even though it is not non_char
                encoded[j, :] = self.onehot_enc_tbl[self.non_char]
        
        return encoded

    def int_enc_seq(self, seq: str) -> list:
        """
        This function integer encodes a sequence.
        """
        # Instead of the below, can do:
        # 1. Replace all non-alphabet characters (other than self.non_char) with self.non_char:
        #    updated_seq = re.sub(f"[^{'|'.join(list(self.alphabet) + [self.non_char])}]", self.non_char, seq)
        # 2. return [self.int_enc_tbl[s] for s in updated_seq]
        
        ret = []
        for s in seq:
            try:
                ret.append(self.int_enc_tbl[s])
            except KeyError:
                # we give it the non_char_val even though it is not non_char
                ret.append(self.int_enc_tbl[self.non_char])
        return ret
        
    def __repr__(self) -> str:
        return f"Alphabet_N_seq_enc({self.alphabet, self.non_char})"
    
    def __str__(self):
        return f"Encoder and decoder representation of sequences over alphabet {self.alphabet} \
        supporting a single non-alphabet character {self.non_char}\n"
