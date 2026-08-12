from dem_hyperelasticity.config import *


class MultiLayerNet(torch.nn.Module):
    def __init__(self, D_in, H, D_out,dropout_prob=0.0):
        """
        In the constructor we instantiate two nn.Linear modules and assign them as
        member variables.
        """
        super(MultiLayerNet, self).__init__()
        self.linear1 = torch.nn.Linear(D_in, H)
        self.dropout1 = torch.nn.Dropout(dropout_prob)
        self.linear2 = torch.nn.Linear(H, H)
        # self.dropout2 = torch.nn.Dropout(dropout_prob)        
        self.linear3 = torch.nn.Linear(H, D_out)


        torch.nn.init.constant_(self.linear1.bias, 0.)
        torch.nn.init.constant_(self.linear2.bias, 0.)
        torch.nn.init.constant_(self.linear3.bias, 0.)

        torch.nn.init.normal_(self.linear1.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear2.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear3.weight, mean=0, std=0.1)

    def forward(self, x):
        """
        In the forward function we accept a Tensor of input data and we must return
        a Tensor of output data. We can use Modules defined in the constructor as
        well as arbitrary operators on Tensors.
        """

        y1 = torch.tanh(self.linear1(x))
        y1 = self.dropout1(y1)
        y2 = torch.tanh(self.linear2(y1))
        # y2 = self.dropout2(y2)
        y = self.linear3(y2)
        return y
