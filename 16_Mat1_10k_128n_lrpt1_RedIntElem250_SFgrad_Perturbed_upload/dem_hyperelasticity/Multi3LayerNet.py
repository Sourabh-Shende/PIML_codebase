from dem_hyperelasticity.config import *


class MultiLayerNet(torch.nn.Module):
    def __init__(self, D_in, H, D_out):
        """
        In the constructor we instantiate two nn.Linear modules and assign them as
        member variables.
        """
        super(MultiLayerNet, self).__init__()
        self.linear1 = torch.nn.Linear(D_in, H)
        self.linear2 = torch.nn.Linear(H, H)
        self.linear3 = torch.nn.Linear(H, H)        
        self.linear4 = torch.nn.Linear(H, D_out)
        # self.linear5 = torch.nn.Linear(H, H)
        # self.linear6 = torch.nn.Linear(H, H)
        # self.linear7 = torch.nn.Linear(H, H)          
        # self.linear8 = torch.nn.Linear(H, D_out)

        torch.nn.init.constant_(self.linear1.bias, 0.)
        torch.nn.init.constant_(self.linear2.bias, 0.)
        torch.nn.init.constant_(self.linear3.bias, 0.)
        torch.nn.init.constant_(self.linear4.bias, 0.)
        # torch.nn.init.constant_(self.linear6.bias, 0.)
        # torch.nn.init.constant_(self.linear7.bias, 0.)
        # torch.nn.init.constant_(self.linear8.bias, 0.)

        torch.nn.init.normal_(self.linear1.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear2.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear3.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear4.weight, mean=0, std=0.1)
        # torch.nn.init.normal_(self.linear6.weight, mean=0, std=0.1)
        # torch.nn.init.normal_(self.linear7.weight, mean=0, std=0.1)
        # torch.nn.init.normal_(self.linear8.weight, mean=0, std=0.1)

    def forward(self, x):
        """
        In the forward function we accept a Tensor of input data and we must return
        a Tensor of output data. We can use Modules defined in the constructor as
        well as arbitrary operators on Tensors.
        """

        y1 = torch.tanh(self.linear1(x))
        y2 = torch.tanh(self.linear2(y1))
        y3 = torch.tanh(self.linear3(y2))
        y = self.linear4(y3)
        # y5 = torch.tanh(self.linear2(y4))
        # y6 = torch.tanh(self.linear3(y5))
        # y7 = torch.tanh(self.linear4(y6))
        # y = self.linear5(y7)
        return y


class MultiLayerNet2(torch.nn.Module):
    def __init__(self, D_in, H, D_out):
        """
        In the constructor we instantiate two nn.Linear modules and assign them as
        member variables.
        """
        super(MultiLayerNet2, self).__init__()
        self.linear1 = torch.nn.Linear(D_in, H)
        self.linear2 = torch.nn.Linear(H, H)        
        self.linear3 = torch.nn.Linear(H, D_out)
        # self.linear5 = torch.nn.Linear(H, H)
        # self.linear6 = torch.nn.Linear(H, H)
        # self.linear7 = torch.nn.Linear(H, H)          
        # self.linear8 = torch.nn.Linear(H, D_out)

        torch.nn.init.constant_(self.linear1.bias, 0.)
        torch.nn.init.constant_(self.linear2.bias, 0.)
        torch.nn.init.constant_(self.linear3.bias, 0.)
        # torch.nn.init.constant_(self.linear6.bias, 0.)
        # torch.nn.init.constant_(self.linear7.bias, 0.)
        # torch.nn.init.constant_(self.linear8.bias, 0.)

        torch.nn.init.normal_(self.linear1.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear2.weight, mean=0, std=0.1)
        torch.nn.init.normal_(self.linear3.weight, mean=0, std=0.1)
        # torch.nn.init.normal_(self.linear6.weight, mean=0, std=0.1)
        # torch.nn.init.normal_(self.linear7.weight, mean=0, std=0.1)
        # torch.nn.init.normal_(self.linear8.weight, mean=0, std=0.1)

    def forward(self, x):
        """
        In the forward function we accept a Tensor of input data and we must return
        a Tensor of output data. We can use Modules defined in the constructor as
        well as arbitrary operators on Tensors.
        """

        activationfunct = torch.nn.Sigmoid()
        y1 = activationfunct(self.linear1(x))        
        y2 = activationfunct(self.linear2(y1))
        y = activationfunct(self.linear2(y2))
        return y